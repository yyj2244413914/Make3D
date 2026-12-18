# -*- coding: utf-8 -*-
"""Make3D 多视角 3D 重建核心模块（与 Windows 移植版 MATLAB image3dstiching 管线对齐）。

完整对应 MATLAB ``image3dstiching`` 的核心流程：
    1. 缩放相机内参（``scale_intrinsics`` ↔ ``ScaleIntrinsicsForImage.m``，支持横竖屏混合）
    2. 单图完整 MRF 推理（``infer_single_view`` ↔ ``OneShot3dEfficient`` + ``ReportPlaneParaMRF``）
    3. 对称 Lowe 比值特征匹配 + 深度引导稠密极线互匹配（``match_views``）
    4. 归一化 8 点 RANSAC + Sampson 非线性精化基础矩阵 F → 本质矩阵 E 分解 4 位姿判别
       （``estimate_fundamental_robust`` / ``decompose_essential``）
    5. 稀疏 Levenberg-Marquardt 两视图 Bundle Adjustment + 迭代重投影剔点
       （``bundle_adjust_two_view`` ↔ ``SparseBAWraper.m``）
    6. 精确 1D 加权 L1 中位数尺度估计与地面高度估计
       （``uniform_depth_scale`` / ``cal_ground_level``）
    7. 屏幕空间加速 Möller-Trumbore 射线遮挡检测 + 遮挡区 NCC 极线匹配补充
       （``detect_occlusion_and_refine`` ↔ ``FindOccluPair`` + ``CorrolationMatch``）
    8. 多视角三角化约束 MRF 再推理（``run_complete_mrf(..., tri_rays=..., tri_depths=..., tri_sups=...)``）
    9. 链式世界位姿复合与 VRML2 / PLY 导出（``NegI`` 坐标系严格对齐 ``PairReInferenceSepRender.m``）
"""
import numpy as np
from scipy import optimize, sparse

from make3d import utils
from make3d.features import (gen_sups, texture_features, shape_features,
                             clean_sup_sky)
from make3d.predict import predict_depth_var, predict_ground_sky
from make3d.mrf import run_complete_mrf

__all__ = [
    'scale_intrinsics',
    'pixels_to_rays',
    'rays_to_pixels',
    'pixel_to_grid_rc',
    'infer_single_view',
    'detect_sift_features',
    'match_symmetric_lowe',
    'estimate_fundamental_robust',
    'decompose_essential',
    'triangulate_depth',
    'bundle_adjust_two_view',
    'uniform_depth_scale',
    'cal_ground_level',
    'constrain_matches_by_depth',
    'densify_epipolar_matches',
    'detect_occlusion_and_refine',
    'reconstruct_pair',
]


# ---------------------------------------------------------------------------
# 1. 相机内参与坐标转换（Make3D 右手系：+X 右，+Y 上，+Z 前）
# ---------------------------------------------------------------------------
def scale_intrinsics(D, H, W):
    """按图像尺寸与横竖屏自适应缩放 Make3D 默认 2272x1704 内参矩阵 K。

    与 MATLAB ``ScaleIntrinsicsForImage.m`` 完全一致：
        K = [[fx, 0, ox], [0, -fy, oy], [0, 0, 1]]
    其中 y 轴取负号以将像素行（向下）映射为 Make3D 相机 +Y（向上）。
    """
    if W >= H:
        sx = W / 2272.0
        sy = H / 1704.0
        fx = D['fx'] * sx
        fy = D['fy'] * sy
        ox = D['Ox'] * sx
        oy = D['Oy'] * sy
    else:
        sx = W / 1704.0
        sy = H / 2272.0
        fx = D['fy'] * sx
        fy = D['fx'] * sy
        ox = D['Oy'] * sx
        oy = D['Ox'] * sy
    K = np.array([[fx, 0.0, ox],
                  [0.0, -fy, oy],
                  [0.0, 0.0, 1.0]], dtype=np.float64)
    return K


def pixels_to_rays(pts, K):
    """像素坐标 (N, 2) [x_col, y_row] → Make3D 单位射线 (N, 3) 与原始规范射线 norm_factor (N,)。"""
    pts = np.asarray(pts, dtype=np.float64)
    if pts.size == 0:
        return np.zeros((0, 3), dtype=np.float64)
    fx, fy = K[0, 0], -K[1, 1]
    ox, oy = K[0, 2], K[1, 2]
    xc = (pts[:, 0] - ox) / fx
    yc = -(pts[:, 1] - oy) / fy
    zc = np.ones_like(xc)
    rays = np.stack([xc, yc, zc], axis=1)
    norms = np.linalg.norm(rays, axis=1, keepdims=True)
    return rays / np.maximum(norms, 1e-12)


def rays_to_pixels(X, K):
    """3D 点 (N, 3)（相机系，+Z 向前）→ 像素坐标 (N, 2) [x_col, y_row] 与正深度掩码 valid (N,)。"""
    X = np.asarray(X, dtype=np.float64)
    if X.size == 0:
        return np.zeros((0, 2), dtype=np.float64), np.zeros(0, dtype=bool)
    z = X[:, 2]
    valid = np.isfinite(z) & (z > 1e-6)
    z_safe = np.where(valid, z, 1.0)
    u = K[0, 0] * (X[:, 0] / z_safe) + K[0, 2]
    v = K[1, 1] * (X[:, 1] / z_safe) + K[1, 2]
    valid = valid & np.isfinite(u) & np.isfinite(v)
    return np.stack([u, v], axis=1), valid


def pixel_to_grid_rc(pts, H, W, grid_h=55, grid_w=305):
    """像素坐标 (N, 2) [x_col, y_row] → Make3D 55x305 深度/超像素网格整数索引 (r, c)。"""
    pts = np.asarray(pts, dtype=np.float64)
    c = np.clip(np.round((pts[:, 0] + 0.5) * grid_w / W - 0.5).astype(np.int64), 0, grid_w - 1)
    r = np.clip(np.round((pts[:, 1] + 0.5) * grid_h / H - 0.5).astype(np.int64), 0, grid_h - 1)
    return r, c


# ---------------------------------------------------------------------------
# 2. 单图完整 MRF 推理（OneShot3dEfficient + ReportPlaneParaMRF）
# ---------------------------------------------------------------------------
def infer_single_view(img, P, D):
    """对单张 RGB 图像执行完整 Make3D 特征提取 + 回归 + 平面参数 MRF 推理。"""
    H, W = img.shape[:2]
    K = scale_intrinsics(D, H, W)
    med_sup, sup1, sup2, sup3, table = gen_sups(img, D)
    Abs, text_sup = texture_features(D, img, sup2, sup1, med_sup,
                                     P['FeaMax'], normalize=True)
    fsup = shape_features(D, sup1, med_sup, table, P['SFeaMax'])
    mask_g, mask_sky = predict_ground_sky(D, Abs, fsup, P['gs'])
    sup, sup_ori, table = clean_sup_sky(D, sup1, mask_sky, table)

    with np.errstate(over='ignore', invalid='ignore'):
        depth, var = predict_depth_var(D, Abs, fsup, P['thiRow'], P['VarRow'])

    finite = depth[np.isfinite(depth)]
    farest = 1.5 * float(np.median(finite)) if finite.size else 250.0
    depth_c = np.clip(np.nan_to_num(depth, nan=farest, posinf=farest, neginf=1.0),
                      1.0, farest)

    k_idx = Abs[:, 0].astype(np.int64)
    sup_size = fsup[(k_idx + 12) // 13, (k_idx - 1) % 13].reshape(
        D['VertYNuDepth'], D['HoriXNuDepth'], order='F')

    fit_depth, ray, ray_ori, info = run_complete_mrf(
        D, img, depth, med_sup, sup, sup_ori, text_sup, sup2, table, sup_size,
        return_info=True)

    return dict(
        img=img, H=H, W=W, K=K, D=dict(D),
        med_sup=med_sup, sup1=sup1, sup2=sup2, table=table,
        Abs=Abs, fsup=fsup, text_sup=text_sup, sup_size=sup_size,
        mask_g=mask_g, mask_sky=mask_sky, sup=sup, sup_ori=sup_ori,
        raw_depth=depth, depth_c=depth_c, var=var, farest=farest,
        fit_depth=fit_depth, ray=ray, ray_ori=ray_ori, info=info,
    )


# ---------------------------------------------------------------------------
# 3. 特征检测与对称互惠匹配（SIFT + Lowe ratio）
# ---------------------------------------------------------------------------
def detect_sift_features(img, nfeatures=8000):
    """提取 SIFT 关键点 (N, 2) [x_col, y_row] 与描述子 (N, 128)。"""
    import cv2
    gray = cv2.cvtColor(img, cv2.COLOR_RGB2GRAY)
    sift = cv2.SIFT_create(nfeatures=nfeatures, contrastThreshold=0.02, edgeThreshold=15)
    kp, des = sift.detectAndCompute(gray, None)
    if des is None or len(kp) < 8:
        return np.zeros((0, 2), dtype=np.float64), None
    pts = np.array([k.pt for k in kp], dtype=np.float64)
    return pts, des


def match_symmetric_lowe(pts1, des1, pts2, des2, ratio=0.78):
    """双向 Lowe 比值测试 + 互惠一致性筛选 → 像素匹配 (pts1_m, pts2_m)。"""
    import cv2
    if des1 is None or des2 is None or len(des1) < 2 or len(des2) < 2:
        return np.zeros((0, 2)), np.zeros((0, 2))
    bf = cv2.BFMatcher(cv2.NORM_L2)
    knn12 = bf.knnMatch(des1, des2, k=2)
    knn21 = bf.knnMatch(des2, des1, k=2)

    fwd = {}
    for pair in knn12:
        if len(pair) == 2 and pair[0].distance < ratio * pair[1].distance:
            fwd[pair[0].queryIdx] = pair[0].trainIdx

    bwd = {}
    for pair in knn21:
        if len(pair) == 2 and pair[0].distance < ratio * pair[1].distance:
            bwd[pair[0].queryIdx] = pair[0].trainIdx

    idx1, idx2 = [], []
    for i, j in fwd.items():
        if bwd.get(j, -1) == i:
            idx1.append(i)
            idx2.append(j)
    if not idx1:
        return np.zeros((0, 2)), np.zeros((0, 2))
    # 空间去重（近似重合的关键点保留唯一对）
    m1 = pts1[idx1]
    m2 = pts2[idx2]
    _, uniq = np.unique(np.round(np.hstack([m1, m2]) * 2.0), axis=0, return_index=True)
    uniq = np.sort(uniq)
    return m1[uniq], m2[uniq]


# ---------------------------------------------------------------------------
# 4. 基础矩阵 F 估计 + Sampson 精化 + E 分解 + 线性三角化
# ---------------------------------------------------------------------------
def _sampson_residuals(F, p1_h, p2_h):
    Fp1 = F @ p1_h.T          # (3, N)
    Ftp2 = F.T @ p2_h.T       # (3, N)
    num = np.sum(p2_h.T * Fp1, axis=0)
    denom = Fp1[0] ** 2 + Fp1[1] ** 2 + Ftp2[0] ** 2 + Ftp2[1] ** 2
    denom = np.maximum(denom, 1e-18)
    return num / np.sqrt(denom)


def _enforce_rank2(F):
    U, s, Vt = np.linalg.svd(F)
    s[2] = 0.0
    F2 = (U * s[None, :]) @ Vt
    nrm = np.linalg.norm(F2)
    return F2 / nrm if nrm > 1e-15 else F2


def estimate_fundamental_robust(pts1, pts2, threshold_px=3.0, min_inliers=15):
    """USAC_MAGSAC/RANSAC 估计 F 并用软 L1 Sampson 残差精化至 rank-2。"""
    import cv2
    if len(pts1) < max(8, min_inliers):
        return None, None
    method = getattr(cv2, 'USAC_MAGSAC', cv2.FM_RANSAC)
    F, mask = cv2.findFundamentalMat(
        pts1.astype(np.float64), pts2.astype(np.float64),
        method=method, ransacReprojThreshold=threshold_px,
        confidence=0.9999, maxIters=5000)
    if F is None or mask is None:
        return None, None
    if F.shape != (3, 3):
        F = F[:3, :3]
    inliers = mask.ravel().astype(bool)
    if inliers.sum() < min_inliers:
        return None, None

    # 非线性 Sampson 精化（soft_l1 抗微弱残余离群点）
    p1_in = np.column_stack([pts1[inliers], np.ones(inliers.sum())])
    p2_in = np.column_stack([pts2[inliers], np.ones(inliers.sum())])
    f0 = (F / max(np.linalg.norm(F), 1e-12)).ravel()

    def _res(f_vec):
        Fm = _enforce_rank2(f_vec.reshape(3, 3))
        return _sampson_residuals(Fm, p1_in, p2_in)

    sol = optimize.least_squares(_res, f0, loss='soft_l1', f_scale=1.5, max_nfev=60)
    F_ref = _enforce_rank2(sol.x.reshape(3, 3))

    p1_all = np.column_stack([pts1, np.ones(len(pts1))])
    p2_all = np.column_stack([pts2, np.ones(len(pts2))])
    err = np.abs(_sampson_residuals(F_ref, p1_all, p2_all))
    inliers2 = err <= threshold_px * 1.2
    if inliers2.sum() >= min_inliers:
        inliers = inliers2
    return F_ref, inliers


def triangulate_depth(R, T, r1, r2):
    """对应 MATLAB ``TriangulateDepth.m``：两单位射线间的最小二乘深度 (l1, l2, err)。

    模型：l1 * (R @ r1) + T ≈ l2 * r2
    r1, r2: (N, 3) 单位射线向量。
    """
    if len(r1) == 0:
        return np.zeros(0), np.zeros(0), np.zeros(0)
    Q1 = (R @ r1.T).T         # (N, 3)
    Q2 = r2                   # (N, 3)
    T = np.asarray(T, dtype=np.float64).ravel()

    a11 = np.sum(Q1 * Q1, axis=1)
    a12 = -np.sum(Q1 * Q2, axis=1)
    a22 = np.sum(Q2 * Q2, axis=1)
    b1 = -(Q1 @ T)
    b2 = (Q2 @ T)

    det = a11 * a22 - a12 * a12
    bad = np.abs(det) < 1e-12
    det_safe = np.where(bad, 1.0, det)

    l1 = (a22 * b1 - a12 * b2) / det_safe
    l2 = (a11 * b2 - a12 * b1) / det_safe
    l1 = np.where(bad | (l1 < 0), 0.0, l1)
    l2 = np.where(bad | (l2 < 0), 0.0, l2)

    diff = (l1[:, None] * Q1 + T[None, :]) - (l2[:, None] * Q2)
    err = np.linalg.norm(diff, axis=1)
    return l1, l2, err


def decompose_essential(E, pts1, pts2, K1, K2):
    """从本质矩阵 E = K2.T @ F @ K1 分解 4 组候选 (R, t)，选出正深度内点最多且重投影误差最小者。"""
    U, _, Vt = np.linalg.svd(E)
    if np.linalg.det(U) < 0:
        U[:, 2] *= -1.0
    if np.linalg.det(Vt) < 0:
        Vt[2, :] *= -1.0
    W = np.array([[0.0, -1.0, 0.0],
                  [1.0, 0.0, 0.0],
                  [0.0, 0.0, 1.0]], dtype=np.float64)

    R_cands = [U @ W @ Vt, U @ W.T @ Vt]
    t_cands = [U[:, 2], -U[:, 2]]
    r1 = pixels_to_rays(pts1, K1)
    r2 = pixels_to_rays(pts2, K2)

    best = None
    best_score = (-1, -np.inf)
    for Rc in R_cands:
        if np.linalg.det(Rc) < 0:
            Rc = -Rc
        for tc in t_cands:
            tc_u = tc / max(np.linalg.norm(tc), 1e-12)
            l1, l2, tri_err = triangulate_depth(Rc, tc_u, r1, r2)
            X1 = l1[:, None] * r1
            X2 = (Rc @ X1.T).T + tc_u
            p1_proj, v1 = rays_to_pixels(X1, K1)
            p2_proj, v2 = rays_to_pixels(X2, K2)
            e1 = np.linalg.norm(p1_proj - pts1, axis=1)
            e2 = np.linalg.norm(p2_proj - pts2, axis=1)
            ok = (l1 > 1e-3) & (l2 > 1e-3) & v1 & v2 & (e1 < 12.0) & (e2 < 12.0)
            n_ok = int(ok.sum())
            med_e = float(np.median(e1[ok] + e2[ok])) if n_ok > 0 else 1e9
            score = (n_ok, -med_e)
            if score > best_score:
                best_score = score
                best = (Rc.copy(), tc_u.copy(), l1, l2, tri_err)
    return best


# ---------------------------------------------------------------------------
# 5. 稀疏两视图 Bundle Adjustment（对应 SparseBAWraper / sba）
# ---------------------------------------------------------------------------
def _rodrigues_to_mat(rv):
    import cv2
    R, _ = cv2.Rodrigues(np.asarray(rv, dtype=np.float64))
    return R


def _mat_to_rodrigues(R):
    import cv2
    rv, _ = cv2.Rodrigues(np.asarray(R, dtype=np.float64))
    return rv.ravel()


def bundle_adjust_two_view(R, t, pts1, pts2, K1, K2, max_reproj_px=3.0, min_inliers=12):
    """两视图稀疏 LM Bundle Adjustment + 迭代重投影剔点，支持不同 K1/K2（横竖屏混合）。

    优化变量：rvec(3), tvec(3), X_3d(3*N)
    残差：cam1 重投影 (2N) + cam2 重投影 (2N) + 1 项基线范数约束 (||t|| - 1)*100
    """
    R = np.asarray(R, dtype=np.float64).copy()
    t = np.asarray(t, dtype=np.float64).ravel()
    t = t / max(np.linalg.norm(t), 1e-12)
    pts1 = np.asarray(pts1, dtype=np.float64)
    pts2 = np.asarray(pts2, dtype=np.float64)
    keep_idx = np.arange(len(pts1))

    fx1, mfy1, ox1, oy1 = K1[0, 0], K1[1, 1], K1[0, 2], K1[1, 2]
    fx2, mfy2, ox2, oy2 = K2[0, 0], K2[1, 1], K2[0, 2], K2[1, 2]

    for round_idx in range(3):
        p1 = pts1[keep_idx]
        p2 = pts2[keep_idx]
        N = len(p1)
        if N < min_inliers:
            break

        r1 = pixels_to_rays(p1, K1)
        r2 = pixels_to_rays(p2, K2)
        l1, l2, tri_err = triangulate_depth(R, t, r1, r2)

        # 初值过滤极端深度/明显误差点，防止稀疏优化病态
        ok0 = (l1 > 1e-2) & (l2 > 1e-2) & np.isfinite(l1) & np.isfinite(l2)
        if round_idx == 0 and ok0.sum() >= min_inliers and ok0.sum() < N:
            keep_idx = keep_idx[ok0]
            p1, p2 = pts1[keep_idx], pts2[keep_idx]
            N = len(p1)
            r1 = pixels_to_rays(p1, K1)
            r2 = pixels_to_rays(p2, K2)
            l1, l2, tri_err = triangulate_depth(R, t, r1, r2)

        l1_safe = np.clip(l1, 1e-2, 1e4)
        X0 = l1_safe[:, None] * r1
        rv0 = _mat_to_rodrigues(R)
        x0 = np.concatenate([rv0, t, X0.ravel()])

        # 构建精确稀疏 Jacobian 掩码（(4N+1) x (6+3N)）
        rows, cols = [], []
        pt_ids = np.arange(N)
        for d in range(3):
            # cam1 u, v 只依赖当前 3D 点 X_i (6 + 3*i + d)
            rows.extend([2 * pt_ids, 2 * pt_ids + 1])
            cols.extend([np.full(N, 6) + 3 * pt_ids + d] * 2)
            # cam2 u, v 依赖 rvec(0..2), tvec(3..5), X_i(6+3i..6+3i+2)
            rows.extend([2 * N + 2 * pt_ids, 2 * N + 2 * pt_ids + 1])
            cols.extend([np.full(N, 6) + 3 * pt_ids + d] * 2)
        for c in range(6):
            rows.extend([2 * N + 2 * pt_ids, 2 * N + 2 * pt_ids + 1])
            cols.extend([np.full(N, c), np.full(N, c)])
        # 最后一行 ||t|| - 1 仅依赖 tvec(3,4,5)
        for c in (3, 4, 5):
            rows.append(np.array([4 * N]))
            cols.append(np.array([c]))

        jac_sp = sparse.coo_matrix(
            (np.ones(sum(len(r) for r in rows), dtype=np.int8),
             (np.concatenate(rows), np.concatenate(cols))),
            shape=(4 * N + 1, 6 + 3 * N),
        ).tocsc()

        def _ba_res(params):
            rv = params[:3]
            tv = params[3:6]
            X = params[6:].reshape(N, 3)
            Rm = _rodrigues_to_mat(rv)

            # cam1 投影
            z1 = np.where(np.abs(X[:, 2]) < 1e-4, 1e-4, X[:, 2])
            e1x = fx1 * (X[:, 0] / z1) + ox1 - p1[:, 0]
            e1y = mfy1 * (X[:, 1] / z1) + oy1 - p1[:, 1]

            # cam2 投影
            X2 = X @ Rm.T + tv[None, :]
            z2 = np.where(np.abs(X2[:, 2]) < 1e-4, 1e-4, X2[:, 2])
            e2x = fx2 * (X2[:, 0] / z2) + ox2 - p2[:, 0]
            e2y = mfy2 * (X2[:, 1] / z2) + oy2 - p2[:, 1]

            out = np.empty(4 * N + 1, dtype=np.float64)
            out[0:2 * N:2] = e1x
            out[1:2 * N:2] = e1y
            out[2 * N:4 * N:2] = e2x
            out[2 * N + 1:4 * N:2] = e2y
            out[4 * N] = 100.0 * (np.linalg.norm(tv) - 1.0)
            return out

        sol = optimize.least_squares(
            _ba_res, x0, jac_sparsity=jac_sp, method='trf',
            loss='huber', f_scale=2.0, max_nfev=60, ftol=1e-6, xtol=1e-6)

        R_new = _rodrigues_to_mat(sol.x[:3])
        t_new = sol.x[3:6]
        t_norm = np.linalg.norm(t_new)
        if t_norm < 1e-12:
            break
        t_new = t_new / t_norm
        X_opt = (sol.x[6:].reshape(N, 3)) / t_norm

        # 评估最终像素重投影误差与两视角三角化一致性
        X2_opt = X_opt @ R_new.T + t_new[None, :]
        p1_pr, v1 = rays_to_pixels(X_opt, K1)
        p2_pr, v2 = rays_to_pixels(X2_opt, K2)
        err1 = np.linalg.norm(p1_pr - p1, axis=1)
        err2 = np.linalg.norm(p2_pr - p2, axis=1)

        l1_new, l2_new, tri_err_new = triangulate_depth(R_new, t_new, r1, r2)
        # 剔除过大误差点与视差角极小点（cos > 0.99985 → < 1° 容易深度爆炸）
        Q1 = (R_new @ r1.T).T
        cos_par = np.clip(np.sum(Q1 * r2, axis=1), -1.0, 1.0)
        good = (v1 & v2 & (X_opt[:, 2] > 1e-3) & (X2_opt[:, 2] > 1e-3)
                & (l1_new > 1e-3) & (l2_new > 1e-3)
                & (err1 <= max_reproj_px) & (err2 <= max_reproj_px)
                & (tri_err_new < 0.08) & (cos_par < 0.99985))

        R, t = R_new, t_new
        if good.sum() < min_inliers:
            break
        if good.all():
            break
        keep_idx = keep_idx[good]

    p1_f = pts1[keep_idx]
    p2_f = pts2[keep_idx]
    r1_f = pixels_to_rays(p1_f, K1)
    r2_f = pixels_to_rays(p2_f, K2)
    l1_f, l2_f, tri_err_f = triangulate_depth(R, t, r1_f, r2_f)
    X_f = l1_f[:, None] * r1_f
    X2_f = (R @ X_f.T).T + t
    p1_pr, _ = rays_to_pixels(X_f, K1)
    p2_pr, _ = rays_to_pixels(X2_f, K2)
    reproj = 0.5 * (np.linalg.norm(p1_pr - p1_f, axis=1)
                    + np.linalg.norm(p2_pr - p2_f, axis=1))
    return R, t, keep_idx, l1_f, l2_f, tri_err_f, reproj


# ---------------------------------------------------------------------------
# 6. 加权 L1 尺度估计（UniformDepthScale.m）与地面高度（CalGroundLevel.m）
# ---------------------------------------------------------------------------
def uniform_depth_scale(d_mono, d_tri, weights=None):
    """精确 1D 加权 L1 尺度估计：min_{s>=0} sum(|(d_mono * s - d_tri) * weights|)。"""
    d_mono = np.asarray(d_mono, dtype=np.float64).ravel()
    d_tri = np.asarray(d_tri, dtype=np.float64).ravel()
    if weights is None:
        weights = np.ones_like(d_mono)
    else:
        weights = np.asarray(weights, dtype=np.float64).ravel()

    valid = (np.isfinite(d_mono) & np.isfinite(d_tri) & np.isfinite(weights)
             & (np.abs(d_mono) > 1e-6) & (d_tri > 1e-4) & (np.abs(weights) > 0))
    if not np.any(valid):
        return 1.0

    d_m = d_mono[valid]
    d_t = d_tri[valid]
    w = np.abs(weights[valid])

    ratios = d_t / d_m
    eff_w = np.abs(d_m) * w
    order = np.argsort(ratios)
    r_s = ratios[order]
    w_s = eff_w[order]
    cum_w = np.cumsum(w_s)
    idx = int(np.searchsorted(cum_w, 0.5 * cum_w[-1], side='left'))
    idx = min(idx, len(r_s) - 1)
    s = float(max(0.0, r_s[idx]))
    return s if np.isfinite(s) and s > 1e-4 else 1.0


def cal_ground_level(v1, v2, s1, s2):
    """对应 ``CalGroundLevel.m``：两视图地面点在视图 1 尺度下的中位 Y 高度。"""
    ys = []
    for v, s in ((v1, s1), (v2, s2)):
        mg = v['mask_g']
        if np.any(mg):
            pos_y = (v['fit_depth'] * s) * v['ray'][1]
            vals = pos_y[mg]
            vals = vals[np.isfinite(vals)]
            if vals.size:
                ys.append(float(np.median(vals)))
    if not ys:
        return -1.5
    return float(np.median(ys))


# ---------------------------------------------------------------------------
# 7. 深度约束匹配过滤 & 局部 NCC 稠密极线补齐
# ---------------------------------------------------------------------------
def constrain_matches_by_depth(pts1, pts2, v1, R, t, K2, s1_init, margin_px=24.0):
    """对应 ``CalMatchSearchRegin.m``：根据视图 1 单目深度区间投影的极线线段剔除离群匹配。"""
    if len(pts1) == 0:
        return np.zeros(0, dtype=bool)
    r_g, c_g = pixel_to_grid_rc(pts1, v1['H'], v1['W'])
    d_mono = v1['fit_depth'][r_g, c_g] * s1_init
    r1 = pixels_to_rays(pts1, v1['K'])

    X_near = (0.35 * d_mono)[:, None] * r1
    X_far = (2.50 * d_mono)[:, None] * r1
    p_near, vn = rays_to_pixels((R @ X_near.T).T + t, K2)
    p_far, vf = rays_to_pixels((R @ X_far.T).T + t, K2)

    seg = p_far - p_near
    seg2 = np.sum(seg * seg, axis=1)
    frac = np.clip(np.sum((pts2 - p_near) * seg, axis=1) / np.maximum(seg2, 1e-9),
                   0.0, 1.0)
    closest = p_near + frac[:, None] * seg
    dist = np.linalg.norm(pts2 - closest, axis=1)
    return vn & vf & (dist <= margin_px)


def densify_epipolar_matches(v1, v2, R, t, s1_init, F,
                             max_corners=900, patch_half=7, ncc_thresh=0.75):
    """沿已求得的两视图极线（由单目深度先验限定短线段）补充高置信度 NCC 局部匹配。"""
    import cv2
    g1 = cv2.cvtColor(v1['img'], cv2.COLOR_RGB2GRAY)
    g2 = cv2.cvtColor(v2['img'], cv2.COLOR_RGB2GRAY)
    H1, W1 = v1['H'], v1['W']
    H2, W2 = v2['H'], v2['W']

    # 只在非天空区域提取角点
    mask1 = np.ones((H1, W1), dtype=np.uint8)
    sky_full = utils.imresize((v1['sup'] == 0).astype(np.uint8) * 255, (H1, W1), mode='nearest')
    mask1[sky_full > 0] = 0

    corners = cv2.goodFeaturesToTrack(
        g1, maxCorners=max_corners, qualityLevel=0.01, minDistance=14, mask=mask1)
    if corners is None or len(corners) == 0:
        return np.zeros((0, 2)), np.zeros((0, 2))
    pts1 = corners.reshape(-1, 2).astype(np.float64)

    # 边界面积留白
    m = patch_half + 2
    inside1 = (pts1[:, 0] >= m) & (pts1[:, 0] < W1 - m) & (pts1[:, 1] >= m) & (pts1[:, 1] < H1 - m)
    pts1 = pts1[inside1]
    if len(pts1) == 0:
        return np.zeros((0, 2)), np.zeros((0, 2))

    r_g, c_g = pixel_to_grid_rc(pts1, H1, W1)
    d_mono = np.maximum(v1['fit_depth'][r_g, c_g] * s1_init, 0.2)
    r1 = pixels_to_rays(pts1, v1['K'])

    X_near = (0.50 * d_mono)[:, None] * r1
    X_far = (2.00 * d_mono)[:, None] * r1
    p_near, vn = rays_to_pixels((R @ X_near.T).T + t, v2['K'])
    p_far, vf = rays_to_pixels((R @ X_far.T).T + t, v2['K'])

    out1, out2 = [], []
    pad = 10
    p2_size = 2 * patch_half + 1
    for i in range(len(pts1)):
        if not (vn[i] and vf[i]):
            continue
        x1, y1 = int(round(pts1[i, 0])), int(round(pts1[i, 1]))
        xmin = max(0, int(np.floor(min(p_near[i, 0], p_far[i, 0]))) - pad - patch_half)
        xmax = min(W2, int(np.ceil(max(p_near[i, 0], p_far[i, 0]))) + pad + patch_half + 1)
        ymin = max(0, int(np.floor(min(p_near[i, 1], p_far[i, 1]))) - pad - patch_half)
        ymax = min(H2, int(np.ceil(max(p_near[i, 1], p_far[i, 1]))) + pad + patch_half + 1)
        if xmax - xmin < p2_size + 2 or ymax - ymin < p2_size + 2:
            continue
        if (xmax - xmin) * (ymax - ymin) > 160 * 160:
            continue
        tmpl = g1[y1 - patch_half:y1 + patch_half + 1, x1 - patch_half:x1 + patch_half + 1]
        if np.std(tmpl) < 8.0:
            continue
        roi = g2[ymin:ymax, xmin:xmax]
        res = cv2.matchTemplate(roi, tmpl, cv2.TM_CCOEFF_NORMED)
        _, max_val, _, max_loc = cv2.minMaxLoc(res)
        if max_val < ncc_thresh:
            continue
        u2 = float(xmin + max_loc[0] + patch_half)
        v2_px = float(ymin + max_loc[1] + patch_half)
        # 检查 Sampson 极线误差 < 2.2 px
        e_sam = abs(float(_sampson_residuals(
            F, np.array([[float(x1), float(y1), 1.0]]), np.array([[u2, v2_px, 1.0]]))[0]))
        if e_sam <= 2.2:
            out1.append([float(x1), float(y1)])
            out2.append([u2, v2_px])

    if not out1:
        return np.zeros((0, 2)), np.zeros((0, 2))
    return np.asarray(out1, dtype=np.float64), np.asarray(out2, dtype=np.float64)


# ---------------------------------------------------------------------------
# 8. 屏幕空间加速 Möller-Trumbore 遮挡检测 + 遮挡区 NCC 极线匹配
# ---------------------------------------------------------------------------
def _build_grid_triangles(sup_ori):
    """为 55x305 网格构建非天空三角面 (M, 3)（以展平索引 0..55*305-1 表示）。"""
    V, H = sup_ori.shape
    non_sky = sup_ori > 0
    rr, cc = np.meshgrid(np.arange(V - 1), np.arange(H - 1), indexing='ij')
    idx00 = rr * H + cc
    idx10 = (rr + 1) * H + cc
    idx01 = rr * H + (cc + 1)
    idx11 = (rr + 1) * H + (cc + 1)

    ok00 = non_sky[rr, cc]
    ok10 = non_sky[rr + 1, cc]
    ok01 = non_sky[rr, cc + 1]
    ok11 = non_sky[rr + 1, cc + 1]

    t1_ok = ok00 & ok10 & ok11
    t2_ok = ok00 & ok11 & ok01
    tris1 = np.stack([idx00[t1_ok], idx10[t1_ok], idx11[t1_ok]], axis=1)
    tris2 = np.stack([idx00[t2_ok], idx11[t2_ok], idx01[t2_ok]], axis=1)
    return np.vstack([tris1, tris2])


def _ray_mesh_depths_projected(ray_dirs_target, pts_src_in_target, tris, K_target,
                               pts_ray_px, max_samples=1500):
    """用投影包围盒筛选 + 向量化 Möller-Trumbore 计算目标相机射线穿透源网格的最近命中点。"""
    uv_src, v_src = rays_to_pixels(pts_src_in_target, K_target)
    t_valid = (v_src[tris[:, 0]] & v_src[tris[:, 1]] & v_src[tris[:, 2]]
               & (pts_src_in_target[tris[:, 0], 2] > 0.2)
               & (pts_src_in_target[tris[:, 1], 2] > 0.2)
               & (pts_src_in_target[tris[:, 2], 2] > 0.2))
    tris_v = tris[t_valid]
    if len(tris_v) == 0 or len(ray_dirs_target) == 0:
        return np.zeros(0, dtype=np.int64), np.zeros(0)

    # 三角形 2D 投影包围盒
    tri_uv = uv_src[tris_v]                             # (M, 3, 2)
    u_min = np.min(tri_uv[:, :, 0], axis=1)
    u_max = np.max(tri_uv[:, :, 0], axis=1)
    v_min = np.min(tri_uv[:, :, 1], axis=1)
    v_max = np.max(tri_uv[:, :, 1], axis=1)

    V0 = pts_src_in_target[tris_v[:, 0]]
    V1 = pts_src_in_target[tris_v[:, 1]]
    V2 = pts_src_in_target[tris_v[:, 2]]
    E1 = V1 - V0
    E2 = V2 - V0

    hit_ray_idx, hit_depth = [], []
    N_r = len(ray_dirs_target)
    step = max(1, N_r // max_samples)
    sample_ids = np.arange(0, N_r, step)
    px_s = pts_ray_px[sample_ids]

    # 分块在候选三角形中做严格 Möller-Trumbore（仅检测包围盒覆盖该像素的极少数三角形）
    for i_idx, (ri, (px_u, px_v)) in enumerate(zip(sample_ids, px_s)):
        cand = np.where((u_min <= px_u) & (px_u <= u_max)
                        & (v_min <= px_v) & (px_v <= v_max))[0]
        if cand.size == 0:
            continue
        d = ray_dirs_target[ri]                         # 射线从原点 (0,0,0) 出发
        e1 = E1[cand]
        e2 = E2[cand]
        pvec = np.cross(d[None, :], e2)
        det = np.sum(e1 * pvec, axis=1)
        ok = np.abs(det) > 1e-8
        if not np.any(ok):
            continue
        inv_det = 1.0 / np.where(ok, det, 1.0)
        tvec = -V0[cand]                                # orig(0) - V0
        u_b = np.sum(tvec * pvec, axis=1) * inv_det
        qvec = np.cross(tvec, e1)
        v_b = np.sum(d[None, :] * qvec, axis=1) * inv_det
        t_dist = np.sum(e2 * qvec, axis=1) * inv_det
        hit = ok & (u_b >= -1e-4) & (v_b >= -1e-4) & (u_b + v_b <= 1.0 + 1e-4) & (t_dist > 0.2)
        if np.any(hit):
            hit_ray_idx.append(ri)
            hit_depth.append(float(np.min(t_dist[hit])))

    return np.asarray(hit_ray_idx, dtype=np.int64), np.asarray(hit_depth, dtype=np.float64)


def detect_occlusion_and_refine(v1, v2, R, t, s1, s2, F, occ_ratio_thresh=1.35):
    """对应 ``FindOccluPair`` + ``CorrolationMatch`` + ``MatchPointsGivenOcclusion``：

    从 view1/view2 网格交叉射线中找出遮挡深度明显不一致区域，沿极线执行 NCC 匹配补充。
    返回 (extra_pts1, extra_pts2)（像素坐标，已通过 Sampson 验证）。
    """
    import cv2
    V, H_g = v1['sup_ori'].shape
    tris1 = _build_grid_triangles(v1['sup_ori'])
    tris2 = _build_grid_triangles(v2['sup_ori'])
    if len(tris1) == 0 or len(tris2) == 0:
        return np.zeros((0, 2)), np.zeros((0, 2))

    # 各自单目局部 3D 点缩放至共同的 BA 参考尺度 (X_cam1 * s1, X_cam2 * s2)
    r1_grid = np.transpose(v1['ray'], (1, 2, 0)).reshape(-1, 3)
    d1_scaled = (v1['fit_depth'] * s1).reshape(-1)
    X1_in_1 = d1_scaled[:, None] * r1_grid
    X1_in_2 = (R @ X1_in_1.T).T + t

    r2_grid = np.transpose(v2['ray'], (1, 2, 0)).reshape(-1, 3)
    d2_scaled = (v2['fit_depth'] * s2).reshape(-1)
    X2_in_2 = d2_scaled[:, None] * r2_grid
    X2_in_1 = (R.T @ (X2_in_2 - t[None, :]).T).T

    # 为每个网格单元预计算目标像平面像素坐标
    # v['ray'] 与 55x305 一一对应
    px1_grid, _ = rays_to_pixels(r1_grid, v1['K'])
    px2_grid, _ = rays_to_pixels(r2_grid, v2['K'])

    # 检查 view2 射线穿透 view1 网格，与 view1 射线穿透 view2 网格
    hit2_idx, occ_d2 = _ray_mesh_depths_projected(
        r2_grid, X1_in_2, tris1, v2['K'], px2_grid, max_samples=1200)
    hit1_idx, occ_d1 = _ray_mesh_depths_projected(
        r1_grid, X2_in_1, tris2, v1['K'], px1_grid, max_samples=1200)

    g1 = cv2.cvtColor(v1['img'], cv2.COLOR_RGB2GRAY)
    g2 = cv2.cvtColor(v2['img'], cv2.COLOR_RGB2GRAY)
    patch_half = 8
    p_size = 2 * patch_half + 1
    out1, out2 = [], []

    # 对 view2 中被 view1 遮挡或遮挡差异大的候选射线，从 occ_d2 附近重投影回 view1 搜索 NCC 匹配
    if hit2_idx.size:
        self_d2 = d2_scaled[hit2_idx]
        ratio2 = np.maximum(self_d2 / np.maximum(occ_d2, 1e-4),
                            occ_d2 / np.maximum(self_d2, 1e-4))
        sel2 = np.where((v2['sup_ori'].reshape(-1)[hit2_idx] > 0) & (ratio2 > occ_ratio_thresh))[0]
        if sel2.size > 250:
            sel2 = sel2[np.linspace(0, sel2.size - 1, 250, dtype=np.int64)]
        for k in sel2:
            ri = hit2_idx[k]
            u2, v2p = int(round(px2_grid[ri, 0])), int(round(px2_grid[ri, 1]))
            if not (patch_half + 1 <= u2 < v2['W'] - patch_half - 1
                    and patch_half + 1 <= v2p < v2['H'] - patch_half - 1):
                continue
            d_cen = occ_d2[k]
            X2_cand = np.array([0.75 * d_cen, 1.35 * d_cen])[:, None] * r2_grid[ri][None, :]
            X1_cand = (R.T @ (X2_cand - t[None, :]).T).T
            p1_seg, val1 = rays_to_pixels(X1_cand, v1['K'])
            if not np.all(val1):
                continue
            xmin = max(0, int(np.floor(np.min(p1_seg[:, 0]))) - 10 - patch_half)
            xmax = min(v1['W'], int(np.ceil(np.max(p1_seg[:, 0]))) + 10 + patch_half + 1)
            ymin = max(0, int(np.floor(np.min(p1_seg[:, 1]))) - 10 - patch_half)
            ymax = min(v1['H'], int(np.ceil(np.max(p1_seg[:, 1]))) + 10 + patch_half + 1)
            if xmax - xmin < p_size + 2 or ymax - ymin < p_size + 2:
                continue
            if (xmax - xmin) * (ymax - ymin) > 160 * 160:
                continue
            tmpl = g2[v2p - patch_half:v2p + patch_half + 1, u2 - patch_half:u2 + patch_half + 1]
            if np.std(tmpl) < 8.0:
                continue
            res = cv2.matchTemplate(g1[ymin:ymax, xmin:xmax], tmpl, cv2.TM_CCOEFF_NORMED)
            _, mval, _, mloc = cv2.minMaxLoc(res)
            if mval >= 0.78:
                u1 = float(xmin + mloc[0] + patch_half)
                v1p = float(ymin + mloc[1] + patch_half)
                e_s = abs(float(_sampson_residuals(
                    F, np.array([[u1, v1p, 1.0]]), np.array([[float(u2), float(v2p), 1.0]]))[0]))
                if e_s <= 2.2:
                    out1.append([u1, v1p])
                    out2.append([float(u2), float(v2p)])

    # 同理检查 view1 射线穿透 view2 网格
    if hit1_idx.size:
        self_d1 = d1_scaled[hit1_idx]
        ratio1 = np.maximum(self_d1 / np.maximum(occ_d1, 1e-4),
                            occ_d1 / np.maximum(self_d1, 1e-4))
        sel1 = np.where((v1['sup_ori'].reshape(-1)[hit1_idx] > 0) & (ratio1 > occ_ratio_thresh))[0]
        if sel1.size > 250:
            sel1 = sel1[np.linspace(0, sel1.size - 1, 250, dtype=np.int64)]
        for k in sel1:
            ri = hit1_idx[k]
            u1, v1p = int(round(px1_grid[ri, 0])), int(round(px1_grid[ri, 1]))
            if not (patch_half + 1 <= u1 < v1['W'] - patch_half - 1
                    and patch_half + 1 <= v1p < v1['H'] - patch_half - 1):
                continue
            d_cen = occ_d1[k]
            X1_cand = np.array([0.75 * d_cen, 1.35 * d_cen])[:, None] * r1_grid[ri][None, :]
            X2_cand = (R @ X1_cand.T).T + t[None, :]
            p2_seg, val2 = rays_to_pixels(X2_cand, v2['K'])
            if not np.all(val2):
                continue
            xmin = max(0, int(np.floor(np.min(p2_seg[:, 0]))) - 10 - patch_half)
            xmax = min(v2['W'], int(np.ceil(np.max(p2_seg[:, 0]))) + 10 + patch_half + 1)
            ymin = max(0, int(np.floor(np.min(p2_seg[:, 1]))) - 10 - patch_half)
            ymax = min(v2['H'], int(np.ceil(np.max(p2_seg[:, 1]))) + 10 + patch_half + 1)
            if xmax - xmin < p_size + 2 or ymax - ymin < p_size + 2:
                continue
            if (xmax - xmin) * (ymax - ymin) > 160 * 160:
                continue
            tmpl = g1[v1p - patch_half:v1p + patch_half + 1, u1 - patch_half:u1 + patch_half + 1]
            if np.std(tmpl) < 8.0:
                continue
            res = cv2.matchTemplate(g2[ymin:ymax, xmin:xmax], tmpl, cv2.TM_CCOEFF_NORMED)
            _, mval, _, mloc = cv2.minMaxLoc(res)
            if mval >= 0.78:
                u2 = float(xmin + mloc[0] + patch_half)
                v2p = float(ymin + mloc[1] + patch_half)
                e_s = abs(float(_sampson_residuals(
                    F, np.array([[float(u1), float(v1p), 1.0]]), np.array([[u2, v2p, 1.0]]))[0]))
                if e_s <= 2.2:
                    out1.append([float(u1), float(v1p)])
                    out2.append([u2, v2p])

    if not out1:
        return np.zeros((0, 2)), np.zeros((0, 2))
    return np.asarray(out1, dtype=np.float64), np.asarray(out2, dtype=np.float64)


# ---------------------------------------------------------------------------
# 9. 完整两视图几何+尺度+三角化重建（PoseMatchEst + Refinement 完整管线）
# ---------------------------------------------------------------------------
def reconstruct_pair(v1, v2, feat1, feat2, min_inliers=18, log_fn=None):
    """两视图完整重建：SIFT 互匹配 → RANSAC F → E 分解 → BA → 深度引导稠密 NCC → BA2 → 遮挡补全。

    返回 dict:
        R, t, s1, s2, ground_level, pts1, pts2, r1, r2, l1, l2, reproj, F,
        n_sift_inliers, n_dense, n_occlu
    若匹配/几何失败则返回 None。
    """
    pts1_all, des1 = feat1
    pts2_all, des2 = feat2

    p1_m, p2_m = match_symmetric_lowe(pts1_all, des1, pts2_all, des2, ratio=0.78)
    if len(p1_m) < min_inliers:
        p1_m, p2_m = match_symmetric_lowe(pts1_all, des1, pts2_all, des2, ratio=0.84)
    if len(p1_m) < min_inliers:
        return None

    F, inl = estimate_fundamental_robust(p1_m, p2_m, threshold_px=3.0, min_inliers=min_inliers)
    if F is None or inl.sum() < min_inliers:
        return None

    p1_in = p1_m[inl]
    p2_in = p2_m[inl]
    E = v2['K'].T @ F @ v1['K']
    dec = decompose_essential(E, p1_in, p2_in, v1['K'], v2['K'])
    if dec is None:
        return None
    R, t, _, _, _ = dec

    # 第 1 轮两视图 BA + 迭代重投影剔点
    R, t, keep1, l1, l2, tri_err, reproj = bundle_adjust_two_view(
        R, t, p1_in, p2_in, v1['K'], v2['K'], max_reproj_px=3.0, min_inliers=12)
    p1_ba = p1_in[keep1]
    p2_ba = p2_in[keep1]
    n_sift_inliers = len(p1_ba)
    if n_sift_inliers < 12:
        return None

    # 初步尺度 s1_init → CalMatchSearchRegin 深度区间过滤
    r_g1, c_g1 = pixel_to_grid_rc(p1_ba, v1['H'], v1['W'])
    d_mono1 = v1['fit_depth'][r_g1, c_g1]
    wei1 = 1.0 / (0.01 + tri_err)
    s1_init = uniform_depth_scale(d_mono1, l1, weights=wei1)

    depth_ok = constrain_matches_by_depth(p1_ba, p2_ba, v1, R, t, v2['K'], s1_init, margin_px=28.0)
    if depth_ok.sum() >= max(16, int(0.6 * n_sift_inliers)):
        p1_ba = p1_ba[depth_ok]
        p2_ba = p2_ba[depth_ok]
        l1 = l1[depth_ok]
        l2 = l2[depth_ok]
        tri_err = tri_err[depth_ok]
        reproj = reproj[depth_ok]

    # 深度引导稠密极线 NCC 匹配
    p1_dense, p2_dense = densify_epipolar_matches(v1, v2, R, t, s1_init, F)
    n_dense = len(p1_dense)
    if n_dense > 0:
        p1_comb = np.vstack([p1_ba, p1_dense])
        p2_comb = np.vstack([p2_ba, p2_dense])
        R2, t2, keep2, l1_2, l2_2, tri2, rep2 = bundle_adjust_two_view(
            R, t, p1_comb, p2_comb, v1['K'], v2['K'], max_reproj_px=2.5, min_inliers=12)
        if len(keep2) >= max(12, len(p1_ba)):
            R, t = R2, t2
            p1_ba, p2_ba = p1_comb[keep2], p2_comb[keep2]
            l1, l2, tri_err, reproj = l1_2, l2_2, tri2, rep2

    # 更新两视图精确尺度
    r_g1, c_g1 = pixel_to_grid_rc(p1_ba, v1['H'], v1['W'])
    r_g2, c_g2 = pixel_to_grid_rc(p2_ba, v2['H'], v2['W'])
    wei = 1.0 / (0.01 + tri_err)
    s1 = uniform_depth_scale(v1['fit_depth'][r_g1, c_g1], l1, weights=wei)
    s2 = uniform_depth_scale(v2['fit_depth'][r_g2, c_g2], l2, weights=wei)

    # 遮挡检测 + NCC 极线补全（对应 FindOccluPair + CorrolationMatch + AddMatch2Model）
    p1_occ, p2_occ = detect_occlusion_and_refine(v1, v2, R, t, s1, s2, F)
    n_occlu = 0
    if len(p1_occ) > 0:
        r1_o = pixels_to_rays(p1_occ, v1['K'])
        r2_o = pixels_to_rays(p2_occ, v2['K'])
        l1_o, l2_o, err_o = triangulate_depth(R, t, r1_o, r2_o)
        X1_o = l1_o[:, None] * r1_o
        X2_o = (R @ X1_o.T).T + t
        pr1, ok1 = rays_to_pixels(X1_o, v1['K'])
        pr2, ok2 = rays_to_pixels(X2_o, v2['K'])
        rep_o = 0.5 * (np.linalg.norm(pr1 - p1_occ, axis=1) + np.linalg.norm(pr2 - p2_occ, axis=1))
        good_o = ok1 & ok2 & (l1_o > 1e-2) & (l2_o > 1e-2) & (rep_o < 2.5) & (err_o < 0.05)
        n_occlu = int(good_o.sum())
        if n_occlu > 0:
            p1_ba = np.vstack([p1_ba, p1_occ[good_o]])
            p2_ba = np.vstack([p2_ba, p2_occ[good_o]])
            l1 = np.concatenate([l1, l1_o[good_o]])
            l2 = np.concatenate([l2, l2_o[good_o]])
            tri_err = np.concatenate([tri_err, err_o[good_o]])
            reproj = np.concatenate([reproj, rep_o[good_o]])
            # 用更完整点集重新精化最终尺度
            r_g1, c_g1 = pixel_to_grid_rc(p1_ba, v1['H'], v1['W'])
            r_g2, c_g2 = pixel_to_grid_rc(p2_ba, v2['H'], v2['W'])
            wei = 1.0 / (0.01 + tri_err)
            s1 = uniform_depth_scale(v1['fit_depth'][r_g1, c_g1], l1, weights=wei)
            s2 = uniform_depth_scale(v2['fit_depth'][r_g2, c_g2], l2, weights=wei)

    gnd = cal_ground_level(v1, v2, s1, s2)
    r1_final = pixels_to_rays(p1_ba, v1['K'])
    r2_final = pixels_to_rays(p2_ba, v2['K'])
    if log_fn:
        log_fn('    匹配统计: SIFT=%d, 稠密NCC=%d, 遮挡补全=%d → 有效三角化=%d, '
               '重投影中位误差=%.2fpx, 尺度 s1=%.3f s2=%.3f'
               % (n_sift_inliers, n_dense, n_occlu, len(p1_ba),
                  float(np.median(reproj)), s1, s2))

    return dict(
        R=R, t=t, s1=s1, s2=s2, ground_level=gnd, F=F,
        pts1=p1_ba, pts2=p2_ba, r1=r1_final, r2=r2_final,
        l1=l1, l2=l2, tri_err=tri_err, reproj=reproj,
        n_sift_inliers=n_sift_inliers, n_dense=n_dense, n_occlu=n_occlu,
    )
