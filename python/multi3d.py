# -*- coding: utf-8 -*-
"""Make3D 多图 3D 重建（Python）—— 成对链式拼接。

对应官方 image3dstiching 的思路（见 docs/image3dstiching_analysis.md）：
    每张图先跑单图 Make3D 管线得到深度图与彩色点云；
    相邻两张图做 SIFT 匹配 → 本质矩阵 RANSAC → 分解相对位姿 (R, t)（|t|=1）；
    用两图在匹配点处的预测深度估计 t 的尺度（对应官方 UniformDepthScale）；
    沿链复合位姿，把所有点云拼进同一世界坐标系，输出合并的彩色 PLY。

用法：
    python multi3d.py <图片文件夹> [-o 输出目录] [--params 参数目录]

说明：
    - 图片需两两有重叠（按文件名排序成链）；不重叠的相邻对会被跳过并警告。
    - 输出：<输出目录>/combined.ply（合并彩色点云，MeshLab 可开）
            <输出目录>/<名>_mesh.wrl 每张图各自的网格。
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


def _log(msg):
    print(msg, flush=True)


def infer_depth(img, P, D):
    """单图管线 → (depth_c 55x305, rays 55x305x3, sup1)。与 make3d.py 同一条链。"""
    med_sup, sup1, sup2, sup3, tab = gen_sups(img, D)
    Abs = texture_features(D, img, sup2, sup1, med_sup, P['FeaMax'], normalize=True)
    fsup = shape_features(D, sup1, med_sup, tab, P['SFeaMax'])
    depth, var = predict_depth_var(D, Abs, fsup, P['thiRow'], P['VarRow'])
    finite = depth[np.isfinite(depth)]
    closest, farest = 1.0, 1.5 * float(np.median(finite)) if finite.size else 250.0
    depth_c = np.clip(np.nan_to_num(depth, nan=farest, posinf=farest, neginf=closest),
                      closest, farest)
    rays = generate_rays(D)
    return depth_c, rays, sup1


def pixel_rays(img, D):
    """任意像素 (u, v) → 单位光线。u 为列（0..W-1），v 为行（0..H-1，顶部为 0）。"""
    H, W = img.shape[:2]
    x = (np.arange(W) + 0.5) / W - D['Ox_default']
    y = (1.0 - (np.arange(H) + 0.5) / H) - D['Oy_default']
    X, Y = np.meshgrid(x, y)
    r = np.stack([D['a_default'] * X, D['b_default'] * Y, np.ones_like(X)], axis=-1)
    return r / np.linalg.norm(r, axis=-1, keepdims=True)


def depth_at_pixels(depth, u, v):
    """像素级深度：取最近深度网格点（55x305 网格中心）的值。"""
    H, W = 55, 305
    r = np.clip(np.round(v * H - 0.5).astype(int), 0, H - 1)
    c = np.clip(np.round(u * W - 0.5).astype(int), 0, W - 1)
    return depth[r, c]


def match_pair(img1, img2, D):
    """SIFT 匹配 + 本质矩阵 RANSAC + 位姿分解。

    返回 (R, t, uv1, uv2)：X_cam1 = R @ X_cam2 + t（|t|=1），uv 为归一化像素坐标，
    或在匹配不足时返回 None。"""
    import cv2
    try:
        sift = cv2.SIFT_create()
    except Exception:
        sift = cv2.ORB_create()
    g1 = cv2.cvtColor(img1, cv2.COLOR_RGB2GRAY)
    g2 = cv2.cvtColor(img2, cv2.COLOR_RGB2GRAY)
    kp1, des1 = sift.detectAndCompute(g1, None)
    kp2, des2 = sift.detectAndCompute(g2, None)
    if des1 is None or des2 is None or len(kp1) < MIN_INLIERS or len(kp2) < MIN_INLIERS:
        return None
    if des1.dtype != np.float32:
        des1 = des1.astype(np.float32)
        des2 = des2.astype(np.float32)
    bf = cv2.BFMatcher(cv2.NORM_L2)
    knn = bf.knnMatch(des1, des2, k=2)
    good = [m for m, n in knn if m.distance < 0.75 * n.distance]
    if len(good) < MIN_INLIERS:
        return None
    pts1 = np.float32([kp1[m.queryIdx].pt for m in good])
    pts2 = np.float32([kp2[m.trainIdx].pt for m in good])
    uv1 = np.stack([pts1[:, 0] / img1.shape[1], 1.0 - pts1[:, 1] / img1.shape[0]], axis=1)
    uv2 = np.stack([pts2[:, 0] / img2.shape[1], 1.0 - pts2[:, 1] / img2.shape[0]], axis=1)
    # 归一化图像平面坐标（单位焦距），与 make3d 相机模型一致
    r1 = np.stack([D['a_default'] * (uv1[:, 0] - D['Ox_default']),
                   D['b_default'] * (uv1[:, 1] - D['Oy_default']),
                   np.ones(len(uv1))], axis=1)
    r2 = np.stack([D['a_default'] * (uv2[:, 0] - D['Ox_default']),
                   D['b_default'] * (uv2[:, 1] - D['Oy_default']),
                   np.ones(len(uv2))], axis=1)
    p1 = (r1[:, :2] / r1[:, 2:3]).astype(np.float32)
    p2 = (r2[:, :2] / r2[:, 2:3]).astype(np.float32)
    K = np.eye(3, dtype=np.float32)
    E, mask = cv2.findEssentialMat(p1, p2, K, method=cv2.RANSAC, prob=0.999,
                                   threshold=1e-3)
    if E is None:
        return None
    n_in, R, t, mask_pose = cv2.recoverPose(E, p1, p2, K)
    if n_in < MIN_INLIERS:
        return None
    # 优先用 findEssentialMat 的 RANSAC 内点（recoverPose 的 mask 可能为 0/2 编码）
    keep = mask.ravel().astype(bool)
    if keep.sum() < MIN_INLIERS:
        keep = mask_pose.ravel() != 0
    if keep.sum() < MIN_INLIERS:
        return None
    uv1 = uv1[keep]
    uv2 = uv2[keep]
    return R, t.ravel(), uv1, uv2


def estimate_scale(R, t, uv1, uv2, depth1, rays1, depth2, rays2):
    """用匹配点处的预测深度估计 t 的尺度（对应官方 UniformDepthScale 的简化版）。

    X2 = R @ X1 + s*t（|t|=1）→ s = median( (d2*r2 - R@(d1*r1)) · t )。
    """
    r1 = np.stack([rays1[(np.clip(np.round(uv1[:, 1] * 55 - 0.5).astype(int), 0, 54),
                         np.clip(np.round(uv1[:, 0] * 305 - 0.5).astype(int), 0, 304))]])
    # 采样匹配点的光线与深度
    i1 = (np.clip(np.round(uv1[:, 1] * 55 - 0.5).astype(int), 0, 54),
          np.clip(np.round(uv1[:, 0] * 305 - 0.5).astype(int), 0, 304))
    i2 = (np.clip(np.round(uv2[:, 1] * 55 - 0.5).astype(int), 0, 54),
          np.clip(np.round(uv2[:, 0] * 305 - 0.5).astype(int), 0, 304))
    rr1 = rays1[i1]
    rr2 = rays2[i2]
    dd1 = depth1[i1]
    dd2 = depth2[i2]
    P1 = dd1[:, None] * rr1
    P2 = dd2[:, None] * rr2
    resid = (P2 - (R @ P1.T).T) @ t
    s = float(np.median(resid))
    if not np.isfinite(s) or abs(s) < 1e-6:
        return None
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description='Make3D 多图 3D 重建（Python，成对链式拼接）')
    ap.add_argument('folder', help='输入图片文件夹（图片需两两有重叠，按文件名排序成链）')
    ap.add_argument('-o', '--out', default=None, help='输出目录（默认 图片文件夹/multi_output）')
    ap.add_argument('--params', default=None, help='Parameters 目录（默认自动查找）')
    args = ap.parse_args(argv)

    t0 = time.time()
    folder = os.path.abspath(args.folder)
    if not os.path.isdir(folder):
        print('文件夹不存在:', folder)
        return 1
    exts = ('.jpg', '.jpeg', '.png', '.bmp', '.JPG', '.PNG')
    images = sorted([f for f in os.listdir(folder) if f.endswith(exts)])
    if len(images) < 1:
        print('文件夹里没有图片')
        return 1
    out_dir = os.path.abspath(args.out) if args.out else os.path.join(folder, 'multi_output')
    os.makedirs(out_dir, exist_ok=True)

    P = utils.load_params(args.params or utils.find_params_dir())

    views = []
    for k, f in enumerate(images):
        D = dict(utils.DEFAULTS)
        img = utils.imread(os.path.join(folder, f))
        _log('[%d/%d] %s (%dx%d)' % (k + 1, len(images), f, img.shape[1], img.shape[0]))
        depth_c, rays, sup1 = infer_depth(img, P, D)
        # 相机系点云（z 向前）与颜色
        X = depth_c[..., None] * rays                      # 55x305x3
        H, W = img.shape[:2]
        uv_grid = np.stack(np.meshgrid((np.arange(305) - 0.5) / 305,
                                       (np.arange(55) - 0.5) / 55), axis=-1)
        uu = np.clip(np.round((uv_grid[..., 0] - D['Ox_default']) * W).astype(int), 0, W - 1)
        vv = np.clip(np.round((1.0 - uv_grid[..., 1]) * H).astype(int), 0, H - 1)
        colors = img[vv, uu]
        views.append(dict(img=img, f=f, depth=depth_c, rays=rays, X=X, colors=colors, D=D))
        _log('    深度 [%.2f, %.2f]，%.1f 秒' % (depth_c.min(), depth_c.max(), time.time() - t0))

    # 成对链式拼接
    R_g, T_g = np.eye(3), np.zeros(3)          # 当前全局位姿
    global_pts, global_cols = [], []
    skipped = []
    for i, v in enumerate(views):
        X = v['X']                              # 55x305x3
        c = v['colors']
        if i > 0:
            m = match_pair(views[i - 1]['img'], v['img'], views[i - 1]['D'])
            if m is None:
                _log('  [%s] 与上一张匹配不足（跳过位姿，按独立视图拼接）' % v['f'])
                skipped.append(v['f'])
            else:
                R, t, uv1, uv2 = m
                s = estimate_scale(R, t, uv1, uv2,
                                   views[i - 1]['depth'], views[i - 1]['rays'],
                                   v['depth'], v['rays'])
                if s is None:
                    _log('  [%s] 尺度估计失败（按独立视图拼接）' % v['f'])
                    skipped.append(v['f'])
                else:
                    R_g = R_g @ R
                    T_g = T_g + R_g @ (t * s)
                    _log('  [%s] 相对位姿 OK，尺度 %.2f（%d 内点）' % (v['f'], s, len(uv1)))
        pts = (R_g @ X.reshape(-1, 3).T).T + T_g
        global_pts.append(pts)
        global_cols.append(c.reshape(-1, 3))

    P_all = np.vstack(global_pts)
    C_all = np.vstack(global_cols)
    _log('合并点云 %d 点，写 PLY...' % P_all.shape[0])
    ply_path = os.path.join(out_dir, 'combined.ply')
    with open(ply_path, 'w', encoding='utf-8') as fp:
        fp.write('ply\nformat ascii 1.0\n')
        fp.write('element vertex %d\n' % P_all.shape[0])
        fp.write('property float x\nproperty float y\nproperty float z\n')
        fp.write('property uchar red\nproperty uchar green\nproperty uchar blue\n')
        fp.write('end_header\n')
        for p, col in zip(P_all, C_all):
            fp.write('%.4f %.4f %.4f %d %d %d\n' % (p[0], p[1], p[2], col[0], col[1], col[2]))

    # 每张图各自的网格（供 watch3D.py 查看）
    for v in views:
        D = v['D']
        pos, tex = positions_and_texcoords(D, v['depth'])
        verts, uvs, tris = build_mesh(pos, tex,
                                      np.full((55, 305), 1, dtype=np.int64))
        stem = os.path.splitext(v['f'])[0]
        write_wrl(os.path.join(out_dir, stem + '_mesh.wrl'), stem + '_mesh',
                  verts, uvs, tris)

    if skipped:
        _log('警告：以下图片与相邻图匹配失败，按独立视图拼接：%s' % ', '.join(skipped))
    _log('完成。总耗时 %.1f 秒。合并点云: %s' % (time.time() - t0, ply_path))
    return 0


if __name__ == '__main__':
    sys.exit(main())
