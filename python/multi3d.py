# -*- coding: utf-8 -*-
"""Make3D 多图 3D 重建（Python）—— 按官方 image3dstiching 源码思路实现。

管线（每一步标注对应的官方源码文件/函数）：
    1. 每张图：单图深度管线（= OneShot3dEfficient 的特征+回归部分，无 MRF）
    2. 相邻图匹配：
       a) SIFT 检测 + 双向比值筛选 + 互惠匹配        （≈ readSurf / symmatchRConS_thre）
       b) 8 点法基础矩阵 RANSAC → 本质矩阵 → 位姿     （≈ GeneralRansac / getFnpt / EstPose）
       c) 用单目预测深度把极线搜索区间压缩成短线段，
          剔除落在区间外的匹配，重新估计位姿           （≈ CalMatchSearchRegin / Vector2Ipoint）
       d) 三角化 + 重投影误差迭代剔点 + 位姿精化       （≈ SparseBAWraper 的两视图迭代 BA，简化版）
       e) 用匹配点处预测深度做稳健尺度拟合             （≈ UniformDepthScale，简化版）
    3. 链式复合位姿：R₂=R₁·R'，T₂=T₁−R₁·R'·T·s      （≈ PairReInferenceSepRender 的复合公式）
    4. 输出：合并彩色点云 combined.ply + 每图网格 + 顶层 VRML 元模型 scene.wrl
             （≈ BuildVrmlMetaModel 的 Inline + Transform 结构）

用法：
    python multi3d.py <图片文件夹> [-o 输出目录] [--params 参数目录]

与官方实现的两点已知差异：
    - 单图部分不含平面参数 MRF（见 README 单图版说明）；
    - SIFT 替代 SURF（官方依赖 32 位 Linux 二进制，OpenCV 主包不含 SURF）；
      两视图 BA 用 solvePnP 精化 + 重投影剔点近似（官方用 sba 库）。
"""
import argparse
import os
import sys
import time

import numpy as np

from make3d import utils
from make3d.features import gen_sups, texture_features, shape_features
from make3d.predict import predict_depth_var
from make3d.mesh import generate_rays, write_wrl, build_mesh, positions_and_texcoords

MIN_INLIERS = 30
DEPTH_RANGE = (0.5, 2.0)      # CalMatchSearchRegin 用的深度不确定性区间（相对预测深度）
SEARCH_MARGIN = 15.0          # 搜索线段邻域（像素）


def _log(msg):
    print(msg, flush=True)


# ---------------------------------------------------------------------------
# 单图管线（同 make3d.py）
# ---------------------------------------------------------------------------
def infer_depth(img, P, D):
    med_sup, sup1, sup2, sup3, tab = gen_sups(img, D)
    Abs = texture_features(D, img, sup2, sup1, med_sup, P['FeaMax'], normalize=True)
    fsup = shape_features(D, sup1, med_sup, tab, P['SFeaMax'])
    depth, var = predict_depth_var(D, Abs, fsup, P['thiRow'], P['VarRow'])
    finite = depth[np.isfinite(depth)]
    closest, farest = 1.0, 1.5 * float(np.median(finite)) if finite.size else 250.0
    depth_c = np.clip(np.nan_to_num(depth, nan=farest, posinf=farest, neginf=closest),
                      closest, farest)
    return depth_c, generate_rays(D), sup1


# ---------------------------------------------------------------------------
# 相机模型工具（与官方 Camera/ 目录一致）
# ---------------------------------------------------------------------------
def pixel_to_ray(uv, D):
    """uv: (N,2) 归一化像素坐标（u=列/W, v=1-行/H，原点在图像中心系）→ (N,3) 单位光线。"""
    r = np.stack([D['a_default'] * (uv[:, 0] - D['Ox_default']),
                  D['b_default'] * (uv[:, 1] - D['Oy_default']),
                  np.ones(uv.shape[0])], axis=1)
    return r / np.linalg.norm(r, axis=1, keepdims=True)


def ray_to_pixel(X, H, W, D):
    """3D 点 (N,3)（相机系，z 向前）→ 像素坐标 (N,2)（u 列、v 行，从顶部计）。"""
    u = (X[:, 0] / X[:, 2] / D['a_default'] + D['Ox_default']) * W
    v = (1.0 - (X[:, 1] / X[:, 2] / D['b_default'] + D['Oy_default'])) * H
    return np.stack([u, v], axis=1)


def depth_grid_at(uv, depth):
    """归一化像素坐标 → 55x305 深度网格的最近值。"""
    r = np.clip(np.round(uv[:, 1] * 55 - 0.5).astype(int), 0, 54)
    c = np.clip(np.round(uv[:, 0] * 305 - 0.5).astype(int), 0, 304)
    return depth[r, c]


# ---------------------------------------------------------------------------
# 匹配（≈ readSurf + symmatch）
# ---------------------------------------------------------------------------
def detect_and_match(img1, img2):
    """SIFT 检测 + 双向 Lowe 比值筛选 + 互惠匹配。返回 (kp1, kp2, uv1, uv2, des1, des2)。"""
    import cv2
    sift = cv2.SIFT_create()
    g1 = cv2.cvtColor(img1, cv2.COLOR_RGB2GRAY)
    g2 = cv2.cvtColor(img2, cv2.COLOR_RGB2GRAY)
    kp1, des1 = sift.detectAndCompute(g1, None)
    kp2, des2 = sift.detectAndCompute(g2, None)
    if des1 is None or des2 is None:
        return None
    bf = cv2.BFMatcher(cv2.NORM_L2)

    def _ratio(des_a, des_b):
        pairs = {}
        knn = bf.knnMatch(des_a, des_b, k=2)
        for m, n in knn:
            if m.distance < 0.75 * n.distance:
                pairs[m.queryIdx] = (m.trainIdx, m.distance)
        return pairs

    fwd = _ratio(des1, des2)
    bwd = _ratio(des2, des1)
    mutual = [i for i, (j, d) in fwd.items() if j in bwd and bwd[j][0] == i]
    if len(mutual) < MIN_INLIERS:
        return None
    uv1 = np.array([[kp1[i].pt[0] / img1.shape[1],
                     1.0 - kp1[i].pt[1] / img1.shape[0]] for i in mutual])
    uv2 = np.array([[kp2[fwd[i][0]].pt[0] / img2.shape[1],
                     1.0 - kp2[fwd[i][0]].pt[1] / img2.shape[0]] for i in mutual])
    return mutual, uv1, uv2, des1, des2, kp1, kp2


# ---------------------------------------------------------------------------
# 位姿（≈ GeneralRansac / getFnpt / EstPose：8 点法 F → E → 分解）
# ---------------------------------------------------------------------------
def pose_from_matches(uv1, uv2, D):
    import cv2
    p1 = pixel_to_ray(uv1, D)[:, :2].astype(np.float32) / pixel_to_ray(uv1, D)[:, 2:3]
    p2 = pixel_to_ray(uv2, D)[:, :2].astype(np.float32) / pixel_to_ray(uv2, D)[:, 2:3]
    K = np.eye(3, dtype=np.float32)
    # 官方用 8 点法估计 F（E=K2'FK1，K 为单位阵时 E=F）
    F, mask = cv2.findFundamentalMat(p1, p2, method=cv2.FM_8POINT + cv2.FM_RANSAC,
                                     ransacReprojThreshold=3e-4, confidence=0.999)
    if F is None:
        return None
    n_in, R, t, _ = cv2.recoverPose(F, p1, p2, K, mask)
    if n_in < MIN_INLIERS:
        return None
    keep = mask.ravel().astype(bool)
    return R, t.ravel(), uv1[keep], uv2[keep]


# ---------------------------------------------------------------------------
# 深度约束搜索（≈ CalMatchSearchRegin + Vector2Ipoint）
# ---------------------------------------------------------------------------
def constrain_by_depth(uv1, uv2, depth1, R, t, H2, W2, D):
    """把 img1 特征点的 3D 深度区间投影到 img2 成短线段，剔除偏离的匹配。

    img1 的点 X = d·r1，d ∈ [DEPTH_RANGE[0]·d_pred, DEPTH_RANGE[1]·d_pred]
    → 投影到 img2 得到线段 [u2_near, u2_far]，匹配点需在其 SEARCH_MARGIN 邻域内。
    """
    r1 = pixel_to_ray(uv1, D)
    d_pred = depth_grid_at(uv1, depth1)
    d_near = DEPTH_RANGE[0] * d_pred
    d_far = DEPTH_RANGE[1] * d_pred
    P_near = d_near[:, None] * r1
    P_far = d_far[:, None] * r1
    # X_cam2 = R @ X + t
    p2_near = ray_to_pixel((R @ P_near.T).T + t, H2, W2, D)
    p2_far = ray_to_pixel((R @ P_far.T).T + t, H2, W2, D)
    # img2 匹配点的像素坐标
    p2 = np.stack([uv2[:, 0] * W2, uv2[:, 1] * H2], axis=1)
    # 点到线段的距离
    seg = p2_far - p2_near
    seg_len2 = np.sum(seg ** 2, axis=1)
    t_frac = np.sum((p2 - p2_near) * seg, axis=1) / np.maximum(seg_len2, 1e-9)
    t_frac = np.clip(t_frac, 0.0, 1.0)
    proj = p2_near + t_frac[:, None] * seg
    dist = np.linalg.norm(p2 - proj, axis=1)
    return dist <= SEARCH_MARGIN


# ---------------------------------------------------------------------------
# 迭代剔点 + 位姿精化（≈ SparseBAWraper 的两视图迭代，简化版）
# ---------------------------------------------------------------------------
def refine_pose(uv1, uv2, R, t, depth1, D, H2, W2, iters=2):
    import cv2
    p1n = pixel_to_ray(uv1, D)[:, :2].astype(np.float32)
    p2n = pixel_to_ray(uv2, D)[:, :2].astype(np.float32)
    K = np.eye(3, dtype=np.float32)
    P1 = np.hstack([np.eye(3), np.zeros((3, 1))]).astype(np.float64)
    P2 = np.hstack([R.astype(np.float64), t[:, None].astype(np.float64)])
    for _ in range(iters):
        # 三角化
        X = cv2.triangulatePoints(P1, P2, p1n.T, p2n.T)
        X = (X[:3] / X[3]).T
        # 正深度 + 重投影误差
        z1 = X[:, 2]
        X2 = (R @ X.T).T + t
        z2 = X2[:, 2]
        e1 = np.linalg.norm(X[:, :2] / X[:, 2:3] - p1n, axis=1)
        e2 = np.linalg.norm(X2[:, :2] / X2[:, 2:3] - p2n, axis=1)
        keep = (z1 > 0) & (z2 > 0) & (e1 < 4e-3) & (e2 < 4e-3)
        if keep.sum() < MIN_INLIERS:
            break
        # 用三角化点做 PnP 精化位姿（轻量 BA 近似）
        Xk = X[keep].astype(np.float64)
        p2k = p2n[keep].reshape(-1, 1, 2)
        ok, rv, tv = cv2.solvePnP(Xk, p2k, K, None, flags=cv2.SOLVEPNP_ITERATIVE)
        if ok:
            R, _ = cv2.Rodrigues(rv)
            t = tv.ravel().astype(np.float64)
            P2 = np.hstack([R, t[:, None]])
            p1n, p2n, uv1, uv2 = p1n[keep], p2n[keep], uv1[keep], uv2[keep]
            break
    return R.astype(np.float64), t, uv1, uv2


# ---------------------------------------------------------------------------
# 尺度估计（≈ UniformDepthScale 的稳健简化版：迭代剔除离群点后最小二乘）
# ---------------------------------------------------------------------------
def estimate_scale(R, t, uv1, uv2, depth1, rays1, depth2, rays2, D):
    d1 = depth_grid_at(uv1, depth1)
    d2 = depth_grid_at(uv2, depth2)
    r1 = pixel_to_ray(uv1, D)
    r2 = pixel_to_ray(uv2, D)
    P1 = d1[:, None] * r1
    P2 = d2[:, None] * r2
    A = (R @ P1.T).T
    # X2 = A + s·t → s·t = P2 - A → s = (P2 - A)·t / |t|²
    s_all = ((P2 - A) @ t) / np.dot(t, t)
    for _ in range(2):
        med = np.median(s_all)
        mad = np.median(np.abs(s_all - med)) + 1e-9
        keep = np.abs(s_all - med) <= 3 * mad
        if keep.sum() < MIN_INLIERS:
            break
        s_all = s_all[keep]
    s = float(np.mean(s_all))
    return s if np.isfinite(s) and abs(s) > 1e-6 else None


# ---------------------------------------------------------------------------
# 主流程（≈ main.m 的逐对 MetricRecon 结构）
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description='Make3D 多图 3D 重建（按官方 image3dstiching 思路）')
    ap.add_argument('folder', nargs='?', default=None,
                    help='输入图片文件夹（默认 python/input；图片两两有重叠，按文件名排序成链）')
    ap.add_argument('-o', '--out', default=None, help='输出目录（默认 图片文件夹/multi_output）')
    ap.add_argument('--params', default=None, help='Parameters 目录（默认自动查找）')
    args = ap.parse_args(argv)

    t0 = time.time()
    if args.folder is None:
        args.folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'input')
    folder = os.path.abspath(args.folder)
    if not os.path.isdir(folder):
        print('文件夹不存在:', folder)
        return 1
    exts = ('.jpg', '.jpeg', '.png', '.bmp', '.JPG', '.PNG')
    images = sorted([f for f in os.listdir(folder) if f.endswith(exts)])
    if not images:
        print('文件夹里没有图片')
        return 1
    out_dir = os.path.abspath(args.out) if args.out else os.path.join(folder, 'multi_output')
    os.makedirs(out_dir, exist_ok=True)

    P = utils.load_params(args.params or utils.find_params_dir())

    # ---- 第 1 步：每张图单图深度（OneShot3dEfficient 的特征+回归部分）----
    views = []
    for k, f in enumerate(images):
        D = dict(utils.DEFAULTS)
        img = utils.imread(os.path.join(folder, f))
        _log('[%d/%d] %s (%dx%d)' % (k + 1, len(images), f, img.shape[1], img.shape[0]))
        depth_c, rays, sup1 = infer_depth(img, P, D)
        X = depth_c[..., None] * rays                     # 相机系点云（z 向前）
        H, W = img.shape[:2]
        ug = (np.arange(305) - 0.5) / 305
        vg = (np.arange(55) - 0.5) / 55
        uu = np.clip(np.round((ug[None, :] - D['Ox_default']) * W).astype(int), 0, W - 1)
        vv = np.clip(np.round((1.0 - vg[:, None]) * H).astype(int), 0, H - 1)
        colors = img[vv, uu]
        views.append(dict(img=img, f=f, depth=depth_c, rays=rays, X=X, colors=colors, D=D))
        _log('    深度 [%.2f, %.2f]，%.1f 秒' % (depth_c.min(), depth_c.max(), time.time() - t0))

    # ---- 第 2~3 步：逐对匹配 + 位姿 + 链式复合 ----
    R_g, T_g = np.eye(3), np.zeros(3)
    meta = []                       # (R_g, T_g, stem) 供元模型
    global_pts, global_cols = [], []
    skipped = []
    for i, v in enumerate(views):
        stem = os.path.splitext(v['f'])[0]
        if i > 0:
            prev = views[i - 1]
            m = detect_and_match(prev['img'], v['img'])
            if m is None:
                _log('  [%s] 匹配不足，按独立视图拼接' % v['f'])
                skipped.append(v['f'])
            else:
                mutual, uv1, uv2, des1, des2, kp1, kp2 = m
                got = pose_from_matches(uv1, uv2, v['D'])
                if got is None:
                    _log('  [%s] 位姿估计失败，按独立视图拼接' % v['f'])
                    skipped.append(v['f'])
                else:
                    R, t, uv1, uv2 = got
                    # CalMatchSearchRegin：用深度压缩搜索区间，剔除后重估
                    H2, W2 = v['img'].shape[:2]
                    keep = constrain_by_depth(uv1, uv2, prev['depth'], R, t, H2, W2, v['D'])
                    _log('  [%s] 深度约束剔除 %d/%d 个匹配' % (v['f'], int((~keep).sum()), keep.size))
                    if keep.sum() >= MIN_INLIERS:
                        got2 = pose_from_matches(uv1[keep], uv2[keep], v['D'])
                        if got2 is not None:
                            R, t, uv1, uv2 = got2
                    # SparseBAWraper：三角化 + 重投影剔点 + PnP 精化
                    R, t, uv1, uv2 = refine_pose(uv1, uv2, R, t, prev['depth'],
                                                 v['D'], H2, W2)
                    # UniformDepthScale：稳健尺度拟合
                    s = estimate_scale(R, t, uv1, uv2, prev['depth'], prev['rays'],
                                       v['depth'], v['rays'], v['D'])
                    if s is None:
                        _log('  [%s] 尺度估计失败，按独立视图拼接' % v['f'])
                        skipped.append(v['f'])
                    else:
                        R_g = R_g @ R
                        T_g = T_g - R_g @ (t * s)
                        _log('  [%s] 位姿 OK：%d 内点，尺度 %.2f' % (v['f'], uv1.shape[0], s))
        pts = (R_g @ v['X'].reshape(-1, 3).T).T + T_g
        global_pts.append(pts)
        global_cols.append(v['colors'].reshape(-1, 3))
        meta.append((R_g.copy(), T_g.copy(), stem))

    # ---- 第 4 步：输出（合并点云 + 每图网格 + VRML 元模型）----
    P_all = np.vstack(global_pts)
    C_all = np.vstack(global_cols)
    ply_path = os.path.join(out_dir, 'combined.ply')
    with open(ply_path, 'w', encoding='utf-8') as fp:
        fp.write('ply\nformat ascii 1.0\n')
        fp.write('element vertex %d\n' % P_all.shape[0])
        fp.write('property float x\nproperty float y\nproperty float z\n')
        fp.write('property uchar red\nproperty uchar green\nproperty uchar blue\n')
        fp.write('end_header\n')
        for p, col in zip(P_all, C_all):
            fp.write('%.4f %.4f %.4f %d %d %d\n' % (p[0], p[1], p[2], col[0], col[1], col[2]))

    for v in views:
        D = v['D']
        pos, tex = positions_and_texcoords(D, v['depth'])
        verts, uvs, tris = build_mesh(pos, tex, np.full((55, 305), 1, dtype=np.int64))
        stem = os.path.splitext(v['f'])[0]
        write_wrl(os.path.join(out_dir, stem + '_mesh.wrl'), stem + '_mesh', verts, uvs, tris)
        # 贴图 jpg（wrl 里引用了 ./<名>_mesh.jpg，watch3D 会把它内嵌作顶点色）
        from PIL import Image
        Image.fromarray(v['img']).save(os.path.join(out_dir, stem + '_mesh.jpg'), quality=95)

    # BuildVrmlMetaModel 结构：Transform{translation,children{Transform{rotation,Inline{url}}}}
    scene_path = os.path.join(out_dir, 'scene.wrl')
    with open(scene_path, 'w', encoding='utf-8') as fp:
        fp.write('#VRML V2.0 utf8\n')
        for Rg, Tg, stem in meta:
            import cv2
            rv, _ = cv2.Rodrigues(Rg.astype(np.float64))
            fp.write('Transform {\n  translation %.4f %.4f %.4f\n  children [\n'
                     '    Transform {\n      rotation %.6f %.6f %.6f %.6f\n'
                     '      children [ Inline { url "%s_mesh.wrl" } ]\n    }\n  ]\n}\n'
                     % (Tg[0], Tg[1], Tg[2], rv[0, 0], rv[1, 0], rv[2, 0], np.linalg.norm(rv),
                        stem))

    if skipped:
        _log('警告：以下图片与相邻图匹配失败，按独立视图拼接：%s' % ', '.join(skipped))
    _log('完成。总耗时 %.1f 秒' % (time.time() - t0))
    _log('合并点云: %s' % ply_path)
    _log('VRML 元模型: %s' % scene_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
