# -*- coding: utf-8 -*-
"""ReportPlaneParaMRF_Conditioned.m 的移植：平面参数 MRF（两轮 L1 优化）。

对应：Inference/RunCompleteMRF_efficient.m + ReportPlaneParaMRF_Conditioned.m
      + SigmoidLogBarrierSolver.m（见 solver.py）
"""
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.ndimage import binary_erosion

from . import utils
from .edges import edge_seg_detection
from .multiscale import multiscale_analyze
from .solver import sigmoid_log_barrier_solver
from .suprayalign import sup_ray_align

__all__ = ['run_complete_mrf', 'report_plane_para_mrf', 'ray_im_position']


def _dbg_dump(name, **arrays):
    """调试用：MAKE3D_DBG 目录存在时保存中间矩阵（与 MATLAB dbg_step*.mat 比对）。"""
    import os
    d = os.environ.get('MAKE3D_DBG')
    if not d:
        return
    os.makedirs(d, exist_ok=True)
    np.savez(os.path.join(d, name + '.npz'),
             **{k: v for k, v in arrays.items() if v is not None})


def ray_im_position(im_y, im_x, a, b, ox, oy):
    """RayImPosition 移植：单位光线 (H,W,3)。"""
    ray = np.stack([a * im_x, b * im_y, np.ones_like(im_y)], axis=-1)
    norm = np.sqrt((ray ** 2).sum(axis=-1, keepdims=True))
    return ray / norm


def expand_sup2sky(sup, mask_sky_eroded):
    """ExpandSup2Sky 移植：把被侵蚀掉的天空带像素分配给最近的非天空超像素。"""
    sup_expand = sup.copy()
    mask_sky_dilate = sup == 0
    rows, cols = np.nonzero(~mask_sky_dilate)
    assign_labels = sup[~mask_sky_dilate]
    bx, by = np.nonzero(mask_sky_dilate != mask_sky_eroded)
    for k in range(bx.size):
        cx, cy = bx[k], by[k]                    # MATLAB: centerX=row, centerY=col
        if not np.any(assign_labels == sup[cx, cy]):
            d2 = (rows - cx) ** 2 + (cols - cy) ** 2
            sup_expand[cx, cy] = assign_labels[int(np.argmin(d2))]
    return sup_expand


def run_complete_mrf(D, img, depth_map, med_sup, sup, sup_ori, textsup, sup2,
                     neighbor_table, sup_size,
                     tri_rays=None, tri_depths=None, tri_sups=None,
                     tri_count_thresh=0.0, return_info=False):
    """RunCompleteMRF_efficient 移植。

    img: 原始 uint8 RGB。返回 (FitDepth 55x305, Ray 3x55x305, RayOri 3x55x305)。
    """
    a, b = D['a_default'], D['b_default']
    ox, oy = D['Ox_default'], D['Oy_default']
    V = D['VertYNuDepth']
    H = D['HoriXNuDepth']

    sample_idx_y = np.tile(np.arange(1, V + 1)[:, None], (1, H))
    sample_idx_x = np.tile(np.arange(1, H + 1)[None, :], (V, 1))
    im_coord_y = ((V + 1 - sample_idx_y) - 0.5) / V - oy
    im_coord_x = (sample_idx_x - 0.5) / H - ox
    ray_ori = ray_im_position(im_coord_y, im_coord_x, a, b, ox, oy)  # 55x305x3
    ray_ori = np.transpose(ray_ori, (2, 0, 1))                        # 3x55x305

    # 直线段检测（在 [SegVertYSize, SegHoriXSize] 上）
    img_seg = utils.imresize_bicubic(img, (D['SegVertYSize'], D['SegHoriXSize']))
    seglist = edge_seg_detection(img_seg, D)

    vb = med_sup[:, utils.mround(np.linspace(1, D['SegHoriXSize'], H)) - 1]
    hb = med_sup[utils.mround(np.linspace(1, D['SegVertYSize'], V)) - 1, :]

    xout, yout = sup_ray_align(sup, vb, hb, sup_size, seglist, sample_idx_x,
                               sample_idx_y)
    im_coord_y = ((V + 1 - yout) - 0.5) / V - oy
    im_coord_x = (xout - 0.5) / H - ox
    ray = ray_im_position(im_coord_y, im_coord_x, a, b, ox, oy)
    ray = np.transpose(ray, (2, 0, 1))                                # 3x55x305

    # 多尺度分割表（Sup{2} + TextSup 12 张）
    out = report_plane_para_mrf(
        D, sup, sup_ori, depth_map, ray_ori, ray, neighbor_table,
        multiscale_table=None, sup2=sup2, textsup=textsup,
        tri_rays=tri_rays, tri_depths=tri_depths, tri_sups=tri_sups,
        tri_count_thresh=tri_count_thresh, return_info=return_info)
    if return_info:
        FitDepth, info = out
        return FitDepth, ray, ray_ori, info
    return out, ray, ray_ori


def report_plane_para_mrf(D, Sup, SupOri, depthMap, RayOri, Ray,
                          SupNeighborTable, multiscale_table=None, sup2=None,
                          textsup=None, tri_rays=None, tri_depths=None,
                          tri_sups=None, tri_count_thresh=0.0,
                          return_info=False):
    """ReportPlaneParaMRF_Conditioned 移植 → FitDepth 55x305。

    multiscale_table: (NuSupSize, 15)（第 0 列为超像素标签）；为 None 时
    MultiScaleFlag=False。sup2/textsup 仅供构建多尺度表（未使用时忽略）。
    """
    MultiScaleSupTable = None
    if multiscale_table is None and sup2 is not None and textsup is not None:
        stack = np.stack([sup2] + [textsup[m][j] for m in range(6)
                                   for j in range(2)], axis=0)
        MultiScaleSupTable = multiscale_analyze(Sup, stack)
    else:
        MultiScaleSupTable = multiscale_table
    V = D['VertYNuDepth']
    H = D['HoriXNuDepth']
    N = V * H

    # ====================== Magic Number（原版逐字） ======================
    StickHori = 5.0
    StickVert = 10.0
    Center = 2.0
    HoriConf = 1.0
    VertConf = 0.01
    BandWith = 1.0
    ClosestDist = 1.0
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        FarestDist = 1.5 * np.nanmedian(depthMap)
    ShiftStick = -0.1
    ShiftCoP = -0.5

    if MultiScaleSupTable is not None:
        multi_scale_flag = True
        n_ms = MultiScaleSupTable.shape[1] - 1
        WeiV = 2.0 * np.ones(n_ms)
        WeiV[0::2] = 6.0
    else:
        multi_scale_flag = False
        WeiV = np.ones(1)
    WeiV = WeiV / WeiV.sum()

    c2 = int(np.ceil(V / 2))
    ground_threshold = np.cos(np.concatenate(
        [np.zeros(V - c2 + 10), np.linspace(0, 15, c2 - 10)]) * np.pi / 180)
    vertical_threshold = np.cos(np.concatenate(
        [5 * np.ones(V - c2), np.linspace(5, 55, c2)]) * np.pi / 180)
    ceiling = 0
    # ====================== 优化参数 ======================
    XNuDecompose = 1
    YNuDecompose = 1
    # ======================================================================

    map_vert = np.linspace(VertConf, 1.0, V)
    map_hori = np.ones(H)                        # linspace(1,1,..) 恒为 1
    VarMap = np.zeros((V, H))                    # FlagEnableVarMap=0 → 全零

    CleanedDepthMap = depthMap.astype(np.float64).copy()
    CleanedDepthMap[depthMap > FarestDist] = np.nan
    Posi3D = np.stack([CleanedDepthMap * RayOri[0],
                       CleanedDepthMap * RayOri[1],
                       CleanedDepthMap * RayOri[2]])          # 3x55x305

    maskSky = Sup == 0
    maskSkyEroded = binary_erosion(maskSky, structure=utils.strel_disk(4))
    SupExpand = expand_sup2sky(Sup, maskSkyEroded)

    NuSup = np.unique(Sup)
    NuSup = NuSup[NuSup != 0]
    NuSupSize = NuSup.size
    max_label = int(Sup.max())
    Sup2Para = np.zeros(max_label + 1, dtype=np.int64)
    Sup2Para[NuSup] = np.arange(1, NuSupSize + 1)

    # ================= 支撑项 / 射线项（块对角，COO 构建） =================
    ray_rows, ray_cols, ray_data = [], [], []
    pos_rows, pos_cols, pos_data = [], [], []
    var_vals = []
    pos_cursor = 0
    YPointer = np.ones(NuSupSize, dtype=np.float64)  # ceiling=0 → 恒 1
    YPosition = np.zeros(NuSupSize, dtype=np.int64)
    depth_flat = CleanedDepthMap.ravel(order='F')
    var_flat = VarMap.ravel(order='F')
    ray3 = Ray.reshape(3, -1, order='F')
    posi3 = Posi3D.reshape(3, -1, order='F')
    sup_flat = Sup.ravel(order='F')
    sup_expand_flat = SupExpand.ravel(order='F')

    for pi, i in enumerate(NuSup):
        mask = sup_expand_flat == i
        pix = np.nonzero(mask)[0]
        cc = np.repeat(np.arange(3 * pi, 3 * pi + 3)[None, :], pix.size, axis=0)
        ray_rows.append(np.repeat(pix, 3))
        ray_cols.append(cc.ravel())
        ray_data.append(ray3[:, mask].T.ravel())

        mask_full = sup_flat == i
        ys_full, xs_full = np.nonzero(mask_full.reshape(V, H, order='F'))
        center_x = int(utils.mround(np.median(xs_full + 1)))   # 用 NaN 剔除前的 mask
        center_y = int(utils.mround(np.median(ys_full + 1)))
        YPosition[pi] = center_y

        mask2 = mask_full & np.isfinite(depth_flat)
        if mask2.any():
            pix2 = np.nonzero(mask2)[0]
            ys = pix2 % V
            xs = pix2 // V
            cc2 = np.repeat(np.arange(3 * pi, 3 * pi + 3)[None, :],
                            pix2.size, axis=0)
            pos_rows.append(np.repeat(
                np.arange(pos_cursor, pos_cursor + pix2.size), 3))
            pos_cursor += pix2.size
            pos_cols.append(cc2.ravel())
            pos_data.append(posi3[:, mask2].T.ravel())
            var_vals.append(var_flat[pix2] * map_vert[ys] * map_hori[xs])

    RayAllM = sp.coo_matrix((np.concatenate(ray_data),
                             (np.concatenate(ray_rows),
                              np.concatenate(ray_cols))),
                            shape=(N, 3 * NuSupSize)).tocsc()
    if pos_data:
        PosiM = sp.coo_matrix((np.concatenate(pos_data),
                               (np.concatenate(pos_rows),
                                np.concatenate(pos_cols))),
                              shape=(pos_cursor, 3 * NuSupSize)).tocsc()
        VarM = np.concatenate(var_vals)
    else:
        PosiM = sp.csc_matrix((0, 3 * NuSupSize))
        VarM = np.zeros(0, dtype=np.float64)

    # ================= 共平面项 CoPM1 / CoPM2 =================
    cop_rows, cop_i_cols, cop_j_cols, cop_data = [], [], [], []
    CoPEstDepth = []
    WeiM = sp.lil_matrix((max_label + 1, max_label + 1))  # ExtractRelationInfo=1

    def _sup_center(s):
        ys, xs = np.nonzero(Sup == s)
        cx = int(utils.mround(np.median(xs + 1)))
        cy = int(utils.mround(np.median(ys + 1)))
        col = np.nonzero((Sup == s)[:, cx - 1])[0]
        if col.size:
            cy = int(utils.mround(np.median(col + 1)))
        return cy - 1, cx - 1

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for i in NuSup:
            neighbors = np.nonzero(SupNeighborTable[i])[0]
            neighbors = neighbors[neighbors > i]
            for j in neighbors:
                cy_i, cx_i = _sup_center(i)
                ray_i = RayOri[:, cy_i, cx_i]
                if multi_scale_flag:
                    vec = (MultiScaleSupTable[Sup2Para[i] - 1, 1:]
                           == MultiScaleSupTable[Sup2Para[j] - 1, 1:])
                    expV = np.exp(-10.0 * (WeiV @ vec + ShiftCoP))
                    wei = 1.0 / (1.0 + expV)
                else:
                    wei = 1.0
                WeiM[i, j] = wei
                mask_i = Sup == i
                CoPEstDepth.append(
                    float(np.fmax(np.median(CleanedDepthMap[mask_i]), ClosestDist)))

                cy_j, cx_j = _sup_center(j)
                ray_j = RayOri[:, cy_j, cx_j]
                row = (ray_i + ray_j) * wei
                pi, pj = Sup2Para[i], Sup2Para[j]
                cop_rows.append(len(cop_rows))
                cop_i_cols.append(np.arange(3 * (pi - 1), 3 * pi))
                cop_j_cols.append(np.arange(3 * (pj - 1), 3 * pj))
                cop_data.append(row)
                mask_j = Sup == j
                CoPEstDepth.append(
                    float(np.fmax(np.median(CleanedDepthMap[mask_j]), ClosestDist)))

    if cop_rows:
        CoPM1 = sp.coo_matrix(
            (np.concatenate(cop_data),
             (np.repeat(np.asarray(cop_rows), 3),
              np.concatenate(cop_i_cols))),
            shape=(len(cop_rows), 3 * NuSupSize)).tocsc()
        CoPM2 = sp.coo_matrix(
            (np.concatenate(cop_data),
             (np.repeat(np.asarray(cop_rows), 3),
              np.concatenate(cop_j_cols))),
            shape=(len(cop_rows), 3 * NuSupSize)).tocsc()
    else:
        CoPM1 = sp.csc_matrix((0, 3 * NuSupSize))
        CoPM2 = sp.csc_matrix((0, 3 * NuSupSize))
    CoPEstDepth = np.asarray(CoPEstDepth, dtype=np.float64)

    # ================= 水平 / 垂直缝合点 =================
    # BounaryPHori = conv2(Sup,[1 -1],'same') ~= 0; BounaryPHori(:,end) = 0;
    # 有效区等价于列 j 与列 j+1 不同（j = 0..W-2）；BounaryPVert 同理为行 i 与行 i+1。
    Bh = np.zeros_like(Sup, dtype=bool)
    Bh[:, :-1] = Sup[:, 1:] != Sup[:, :-1]
    Bv = np.zeros_like(Sup, dtype=bool)
    Bv[:-1, :] = Sup[1:, :] != Sup[:-1, :]
    Bhf = Bh.ravel(order='F')
    Bvf = Bv.ravel(order='F')

    # ---------- 水平方向 ----------
    MAX_POINTS_STITCH_HORI = 2
    DIST_HORI = 0.4
    DIST_HORI_ONLYCOL = -0.5
    parsed = np.zeros((max_label + 1, max_label + 1), dtype=np.int64)
    neigh_cnt = np.zeros((max_label + 1, max_label + 1), dtype=np.int64)
    rec1 = np.zeros((max_label + 1, max_label + 1), dtype=np.int64)
    rec2 = np.zeros((max_label + 1, max_label + 1), dtype=np.int64)
    added_hori = []
    for l in NuSup:
        boundaries = np.nonzero(Bhf & (sup_flat == l))[0] + 1    # 1 基
        for i in boundaries:
            j = i + V
            si, sj = sup_flat[i - 1], sup_flat[j - 1]
            if si == 0 or sj == 0:
                continue
            parsed[si, sj] += 1
            cnt = neigh_cnt[si, sj]
            if cnt == 0:
                rec1[si, sj] = i
            elif cnt >= MAX_POINTS_STITCH_HORI:
                continue
            elif cnt == 1:
                rowN = (i + V - 1) // V
                colN = i % V
                rowN_older = (rec1[si, sj] + V - 1) // V
                colN_older = rec1[si, sj] % V
                if (abs(rowN - rowN_older) + (V / H) * abs(colN - colN_older)
                        > DIST_HORI and abs(colN - colN_older) > DIST_HORI_ONLYCOL):
                    rec2[si, sj] = i
                else:
                    continue
            elif cnt == 2:                       # MAX=2 时不可达（原版注释假设 3）
                rowN = (i + V - 1) // V
                colN = i % V
                rowN_older1 = (rec1[si, sj] + V - 1) // V
                colN_older1 = rec1[si, sj] % V
                rowN_older2 = (rec2[si, sj] + V - 1) // V
                colN_older2 = rec2[si, sj] % V
                if not ((abs(rowN - rowN_older1) + (V / H) * abs(colN - colN_older1) > DIST_HORI)
                        and (abs(rowN - rowN_older2) + (V / H) * abs(colN - colN_older2) > DIST_HORI)):
                    continue
            neigh_cnt[si, sj] += 1
            added_hori.append(i)

    hi_rows, hi_cols, hi_data = [], [], []
    hj_rows, hj_cols, hj_data = [], [], []
    WeightHoriNeighborStitch = []
    EstDepHoriStick = []
    ray_ori_flat = RayOri.reshape(3, -1, order='F')
    for i in added_hori:
        j = i + V
        si, sj = sup_flat[i - 1], sup_flat[j - 1]
        WeightHoriNeighborStitch.append(
            parsed[si, sj] / neigh_cnt[si, sj])
        t1, t2 = Sup2Para[si], Sup2Para[sj]
        ray_b = ray_ori_flat[:, i - 1]
        if multi_scale_flag:
            vec = (MultiScaleSupTable[t1 - 1, 1:]
                   == MultiScaleSupTable[t2 - 1, 1:])
            expV = np.exp(-10.0 * (WeiV @ vec + ShiftStick))
            beta_temp = StickHori * (0.5 + 1.0 / (1.0 + expV))
        else:
            beta_temp = StickHori
        hi_rows.append(len(hi_rows))
        hi_cols.append(np.arange(3 * (t1 - 1), 3 * t1))
        hi_data.append(ray_b * beta_temp)
        hj_rows.append(len(hj_rows))
        hj_cols.append(np.arange(3 * (t2 - 1), 3 * t2))
        hj_data.append(ray_b * beta_temp)
        EstDepHoriStick.append(
            float(np.sqrt(np.fmax(depth_flat[i - 1], ClosestDist)
                          * np.fmax(depth_flat[j - 1], ClosestDist))))

    if hi_rows:
        HoriStickM_i = sp.coo_matrix(
            (np.concatenate(hi_data),
             (np.repeat(np.asarray(hi_rows), 3), np.concatenate(hi_cols))),
            shape=(len(hi_rows), 3 * NuSupSize)).tocsc()
        HoriStickM_j = sp.coo_matrix(
            (np.concatenate(hj_data),
             (np.repeat(np.asarray(hj_rows), 3), np.concatenate(hj_cols))),
            shape=(len(hj_rows), 3 * NuSupSize)).tocsc()
    else:
        HoriStickM_i = sp.csc_matrix((0, 3 * NuSupSize))
        HoriStickM_j = sp.csc_matrix((0, 3 * NuSupSize))
    WeightHoriNeighborStitch = np.asarray(WeightHoriNeighborStitch)
    EstDepHoriStick = np.asarray(EstDepHoriStick)

    # ---------- 垂直方向 ----------
    MAX_POINTS_STITCH_VERT = 4
    DIST_VERT = 0.1
    DIST_VERT_ONLYCOL = -0.5
    parsed = np.zeros((max_label + 1, max_label + 1), dtype=np.int64)
    neigh_cnt = np.zeros((max_label + 1, max_label + 1), dtype=np.int64)
    rec1 = np.zeros((max_label + 1, max_label + 1), dtype=np.int64)
    rec2 = np.zeros((max_label + 1, max_label + 1), dtype=np.int64)
    added_vert = []
    for l in NuSup:
        boundaries = np.nonzero(Bvf & (sup_flat == l))[0] + 1
        for i in boundaries:
            j = i + 1
            si, sj = sup_flat[i - 1], sup_flat[j - 1]
            if si == 0 or sj == 0:
                continue
            parsed[si, sj] += 1
            cnt = neigh_cnt[si, sj]
            if cnt == 0:
                rec1[si, sj] = i
            elif cnt >= MAX_POINTS_STITCH_VERT:
                continue
            elif cnt == 1:
                rowN = (i + V - 1) // V
                colN = i % V
                rowN_older = (rec1[si, sj] + V - 1) // V
                colN_older = rec1[si, sj] % V
                if (abs(rowN - rowN_older) + (V / H) * abs(colN - colN_older)
                        > DIST_VERT and abs(colN - colN_older) > DIST_VERT_ONLYCOL):
                    rec2[si, sj] = i
                else:
                    continue
            elif cnt == 2:
                rowN = (i + V - 1) // V
                colN = i % V
                rowN_older1 = (rec1[si, sj] + V - 1) // V
                colN_older1 = rec1[si, sj] % V
                rowN_older2 = (rec2[si, sj] + V - 1) // V
                colN_older2 = rec2[si, sj] % V
                if not ((abs(rowN - rowN_older1) + (V / H) * abs(colN - colN_older1) > DIST_VERT)
                        and (abs(rowN - rowN_older2) + (V / H) * abs(colN - colN_older2) > DIST_VERT)):
                    continue
            neigh_cnt[si, sj] += 1
            added_vert.append(i)

    vi_rows, vi_cols, vi_data = [], [], []
    vj_rows, vj_cols, vj_data = [], [], []
    WeightVertNeighborStitch = []
    EstDepVertStick = []
    for i in added_vert:
        j = i + 1
        si, sj = sup_flat[i - 1], sup_flat[j - 1]
        WeightVertNeighborStitch.append(parsed[si, sj] / neigh_cnt[si, sj])
        t1, t2 = Sup2Para[si], Sup2Para[sj]
        ray_b = ray_ori_flat[:, i - 1]
        if multi_scale_flag:
            vec = (MultiScaleSupTable[t1 - 1, 1:]
                   == MultiScaleSupTable[t2 - 1, 1:])
            expV = np.exp(-10.0 * (WeiV @ vec + ShiftStick))
            beta_temp = StickVert * (0.5 + 1.0 / (1.0 + expV))
        else:
            beta_temp = StickVert
        vi_rows.append(len(vi_rows))
        vi_cols.append(np.arange(3 * (t1 - 1), 3 * t1))
        vi_data.append(ray_b * beta_temp)
        vj_rows.append(len(vj_rows))
        vj_cols.append(np.arange(3 * (t2 - 1), 3 * t2))
        vj_data.append(ray_b * beta_temp)
        EstDepVertStick.append(
            float(np.sqrt(np.fmax(depth_flat[i - 1], ClosestDist)
                          * np.fmax(depth_flat[j - 1], ClosestDist))))

    if vi_rows:
        VertStickM_i = sp.coo_matrix(
            (np.concatenate(vi_data),
             (np.repeat(np.asarray(vi_rows), 3), np.concatenate(vi_cols))),
            shape=(len(vi_rows), 3 * NuSupSize)).tocsc()
        VertStickM_j = sp.coo_matrix(
            (np.concatenate(vj_data),
             (np.repeat(np.asarray(vj_rows), 3), np.concatenate(vj_cols))),
            shape=(len(vj_rows), 3 * NuSupSize)).tocsc()
    else:
        VertStickM_i = sp.csc_matrix((0, 3 * NuSupSize))
        VertStickM_j = sp.csc_matrix((0, 3 * NuSupSize))
    WeightVertNeighborStitch = np.asarray(WeightVertNeighborStitch)
    EstDepVertStick = np.asarray(EstDepVertStick)

    # ================= 第一轮优化（单块分解） =================
    SubSup = NuSup.copy()
    SubSupPtr = np.vstack([3 * Sup2Para[SubSup] - 2,
                           3 * Sup2Para[SubSup] - 1,
                           3 * Sup2Para[SubSup]]).ravel(order='F')   # 1 基
    BoundarySupPtr = np.array([], dtype=np.int64)
    NuSubSupSize = SubSup.size

    def _filter_rows(M):
        keep = np.asarray(M.getnnz(axis=1) == 3).ravel()
        return M[keep], keep

    NewRayAllM, _ = _filter_rows(RayAllM[:, SubSupPtr - 1])
    NewPosiM, keep_pos = _filter_rows(PosiM[:, SubSupPtr - 1])
    NewVarM = VarM[keep_pos]

    NewCoPM = CoPM1[:, SubSupPtr - 1] - CoPM2[:, SubSupPtr - 1]
    if BoundarySupPtr.size:
        NewCoPMBound = (CoPM1[:, BoundarySupPtr - 1]
                        - CoPM2[:, BoundarySupPtr - 1])
    else:
        NewCoPMBound = sp.csc_matrix((CoPM1.shape[0], 0))
    # MATLAB: tar = sum(NewCoPM ~= 0,2) + sum(NewCoPMBound ~= 0,2) == 6;
    # 注意 MATLAB 中 + 优先级高于 ==；且 CoPEstDepth 长度为 2*M，逻辑索引只取前 M 项。
    tar_cop = (np.asarray(NewCoPM.getnnz(axis=1)).ravel()
               + np.asarray(NewCoPMBound.getnnz(axis=1)).ravel()) == 6
    if BoundarySupPtr.size:
        bound_cop = np.asarray(
            NewCoPMBound @ PlaneParaFixed[BoundarySupPtr - 1]).ravel()
    else:
        bound_cop = np.zeros(CoPM1.shape[0])
    NewCoPM = NewCoPM[tar_cop]
    NewCoPMBound = bound_cop[tar_cop]
    NewCoPEstDepth = CoPEstDepth[:tar_cop.size][tar_cop]

    NewHoriStickM = (HoriStickM_i[:, SubSupPtr - 1]
                     - HoriStickM_j[:, SubSupPtr - 1])
    NewVertStickM = (VertStickM_i[:, SubSupPtr - 1]
                     - VertStickM_j[:, SubSupPtr - 1])
    if BoundarySupPtr.size:
        NewHoriStickMBound = (HoriStickM_i[:, BoundarySupPtr - 1]
                              - HoriStickM_j[:, BoundarySupPtr - 1])
        NewVertStickMBound = (VertStickM_i[:, BoundarySupPtr - 1]
                              - VertStickM_j[:, BoundarySupPtr - 1])
    else:
        NewHoriStickMBound = sp.csc_matrix((HoriStickM_i.shape[0], 0))
        NewVertStickMBound = sp.csc_matrix((VertStickM_i.shape[0], 0))
    tar_h = (np.asarray(NewHoriStickM.getnnz(axis=1)).ravel()
             + np.asarray(NewHoriStickMBound.getnnz(axis=1)).ravel()) == 6
    tar_v = (np.asarray(NewVertStickM.getnnz(axis=1)).ravel()
             + np.asarray(NewVertStickMBound.getnnz(axis=1)).ravel()) == 6
    if BoundarySupPtr.size:
        bound_h = np.asarray(
            NewHoriStickMBound @ PlaneParaFixed[BoundarySupPtr - 1]).ravel()
        bound_v = np.asarray(
            NewVertStickMBound @ PlaneParaFixed[BoundarySupPtr - 1]).ravel()
    else:
        bound_h = np.zeros(HoriStickM_i.shape[0])
        bound_v = np.zeros(VertStickM_i.shape[0])
    NewHoriStickM = NewHoriStickM[tar_h]
    NewVertStickM = NewVertStickM[tar_v]
    NewEstDepHoriStick = EstDepHoriStick[tar_h]
    NewEstDepVertStick = EstDepVertStick[tar_v]
    NewWeightHoriNeighborStitch = WeightHoriNeighborStitch[tar_h]
    NewWeightVertNeighborStitch = WeightVertNeighborStitch[tar_v]
    NewHoriStickMBound = bound_h[tar_h]
    NewVertStickMBound = bound_v[tar_v]

    WeightsSelfTerm = 1.0 / np.exp(np.abs(NewVarM) / BandWith)

    # 可选的多视图三角化深度约束（对齐 PlaneParaMRFTriangulateOneShot）
    if tri_rays is not None and tri_depths is not None and tri_sups is not None and len(tri_depths) > 0:
        t_rays = np.asarray(tri_rays, dtype=np.float64).reshape(-1, 3)
        t_deps = np.asarray(tri_depths, dtype=np.float64).ravel()
        t_sups = np.asarray(tri_sups, dtype=np.int64).ravel()
        v_tri = ((t_sups > 0) & (t_sups <= max_label)
                 & np.isfinite(t_deps) & (t_deps > 0.1) & (t_deps < FarestDist)
                 & np.all(np.isfinite(t_rays), axis=1))
        if np.any(v_tri):
            pi_tri = Sup2Para[t_sups[v_tri]]
            keep_p = pi_tri > 0
            pi_tri = pi_tri[keep_p]
            r_tri = t_rays[v_tri][keep_p]
            d_tri = t_deps[v_tri][keep_p]
        else:
            pi_tri = np.zeros(0, dtype=np.int64)
            r_tri = np.zeros((0, 3), dtype=np.float64)
            d_tri = np.zeros(0, dtype=np.float64)
        if pi_tri.size > 0:
            n_tri = pi_tri.size
            tri_rows = np.repeat(np.arange(n_tri), 3)
            tri_cols = np.stack([3 * (pi_tri - 1), 3 * (pi_tri - 1) + 1, 3 * (pi_tri - 1) + 2], axis=1).ravel()
            tri_vals = (r_tri * d_tri[:, None]).ravel()
            PosiTriM = sp.coo_matrix((tri_vals, (tri_rows, tri_cols)), shape=(n_tri, 3 * NuSupSize)).tocsc()
            counts_tri = np.bincount(pi_tri - 1, minlength=NuSupSize)
            shift_tri = (tri_count_thresh * 1.5) / 2.0
            logistic = 1.0 / (1.0 + np.exp(-np.clip(counts_tri[pi_tri - 1] - shift_tri, -50.0, 50.0)))
            tri_wei = 199.0 * logistic + 1.0
        else:
            PosiTriM = sp.csc_matrix((0, 3 * NuSupSize))
            tri_wei = np.zeros(0, dtype=np.float64)
    else:
        PosiTriM = sp.csc_matrix((0, 3 * NuSupSize))
        tri_wei = np.zeros(0, dtype=np.float64)

    A_blocks = [
        sp.diags(WeightsSelfTerm) @ NewPosiM,
        sp.diags(NewCoPEstDepth * Center) @ NewCoPM,
        sp.diags(NewEstDepHoriStick * NewWeightHoriNeighborStitch) @ NewHoriStickM,
        sp.diags(NewEstDepVertStick * NewWeightVertNeighborStitch) @ NewVertStickM,
    ]
    b_blocks = [
        np.ones(NewPosiM.shape[0]) * WeightsSelfTerm,
        -NewCoPMBound * NewCoPEstDepth * Center,
        -NewHoriStickMBound * NewEstDepHoriStick * NewWeightHoriNeighborStitch,
        -NewVertStickMBound * NewEstDepVertStick * NewWeightVertNeighborStitch,
    ]
    if PosiTriM.shape[0] > 0:
        A_blocks.insert(1, sp.diags(tri_wei) @ PosiTriM)
        b_blocks.insert(1, tri_wei)
    A = sp.vstack(A_blocks).tocsc()
    b = np.concatenate(b_blocks)

    temp = np.zeros(3 * NuSubSupSize)
    temp[np.arange(1, 3 * NuSubSupSize, 3)] = YPointer[Sup2Para[SubSup] - 1]
    tempM = sp.diags(temp).tocsr()
    keep_t = np.asarray(tempM.getnnz(axis=1) > 0).ravel()
    tempM = tempM[keep_t]
    S = sp.vstack([tempM, NewRayAllM, -NewRayAllM]).tocsc()
    inq = np.concatenate([
        np.zeros(tempM.shape[0]),
        np.full(NewRayAllM.shape[0], -1.0 / ClosestDist),
        np.full(NewRayAllM.shape[0], 1.0 / FarestDist),
    ])

    Para = dict(ClosestDist=ClosestDist, FarestDist=FarestDist,
                ptry=None, ptrz=None, Dist_Start=None)
    _dbg_dump('dbg_py_step1', A=A.toarray(), b=b, S=S.toarray(), inq=inq,
              SubSupPtr=SubSupPtr, WeightsSelfTerm=WeightsSelfTerm,
              NewPosiM=NewPosiM.toarray(), NewCoPM=NewCoPM.toarray(),
              NewHoriStickM=NewHoriStickM.toarray(),
              NewVertStickM=NewVertStickM.toarray(),
              NewRayAllM=NewRayAllM.toarray(), NewCoPMBound=NewCoPMBound,
              NewHoriStickMBound=NewHoriStickMBound,
              NewVertStickMBound=NewVertStickMBound,
              NewCoPEstDepth=NewCoPEstDepth,
              NewEstDepHoriStick=NewEstDepHoriStick,
              NewEstDepVertStick=NewEstDepVertStick,
              NewWeightHoriNeighborStitch=NewWeightHoriNeighborStitch,
              NewWeightVertNeighborStitch=NewWeightVertNeighborStitch)
    x, alfa, status = sigmoid_log_barrier_solver(Para, A, b, S, inq, 0)
    if np.any(S @ x + inq > 0):
        print('Inequality not satisfied')
    elif status == 2:
        print('     : 第 1 轮优化成功 (alfa=%.3f)' % alfa)

    PlanePara = np.full(3 * NuSupSize, np.nan)
    PlanePara[SubSupPtr - 1] = x
    PlaneParaM = PlanePara.reshape(3, NuSupSize, order='F')

    # ---- 投影射线到平面 → FitDepthPPCP / Position3DFitedPPCP ----
    FitDepthPPCP = np.full(N, FarestDist)
    sel = ~maskSkyEroded.ravel(order='F')
    planes = PlaneParaM[:, Sup2Para[sup_expand_flat[sel]] - 1]
    rays_sel = ray3[:, sel]
    FitDepthPPCP[sel] = 1.0 / np.sum(planes * rays_sel, axis=0)
    FitDepthPPCP = FitDepthPPCP.reshape(V, H, order='F')
    Position3DFitedPPCP = (FitDepthPPCP[..., None]
                           * np.transpose(Ray, (1, 2, 0)))       # 55x305x3

    # ================= 第二轮优化 =================
    normPara = np.sqrt((PlaneParaM ** 2).sum(axis=0))
    normalizedPara = PlaneParaM / normPara[None, :]
    groundPara = (np.abs(normalizedPara[1, :])
                  >= ground_threshold[YPosition - 1])
    verticalPara = (np.abs(normalizedPara[1, :])
                    <= vertical_threshold[YPosition - 1])
    groundParaInd = np.nonzero(groundPara)[0] + 1                # 1 基
    verticalParaInd = np.nonzero(verticalPara)[0] + 1
    indexVertical = verticalParaInd * 3 - 1
    indexGroundX = groundParaInd * 3 - 2
    indexGroundZ = groundParaInd * 3

    FlagRemoveVerticalSupport = 1
    p2_rows, p2_cols, p2_data = [], [], []
    var2 = []
    p2_cursor = 0
    pos_ppcp_flat = Position3DFitedPPCP.reshape(-1, 3, order='F')
    for pi, i in enumerate(NuSup):
        mask = sup_flat == i
        if (Sup2Para[i] in verticalParaInd) and FlagRemoveVerticalSupport:
            mask = np.zeros(N, dtype=bool)
        pix = np.nonzero(mask)[0]
        if pix.size:
            cc = np.repeat(np.arange(3 * pi, 3 * pi + 3)[None, :],
                           pix.size, axis=0)
            p2_rows.append(np.repeat(
                np.arange(p2_cursor, p2_cursor + pix.size), 3))
            p2_cursor += pix.size
            p2_cols.append(cc.ravel())
            p2_data.append(pos_ppcp_flat[pix, :].ravel())
            var2.append(np.zeros(pix.size))
    if p2_data:
        PosiMPPCP = sp.coo_matrix(
            (np.concatenate(p2_data),
             (np.concatenate(p2_rows), np.concatenate(p2_cols))),
            shape=(p2_cursor, 3 * NuSupSize)).tocsc()
        VarM2 = np.concatenate(var2)
    else:
        PosiMPPCP = sp.csc_matrix((0, 3 * NuSupSize))
        VarM2 = np.zeros(0, dtype=np.float64)

    PlanePara2 = np.full(3 * NuSupSize, np.nan)
    SubSup2 = SubSup
    SubSupPtr2 = SubSupPtr
    SubSup2Para = np.zeros(max_label + 1, dtype=np.int64)
    SubSup2Para[SubSup2] = np.arange(1, NuSubSupSize + 1)

    NewRayAllM, _ = _filter_rows(RayAllM[:, SubSupPtr2 - 1])
    NewPosiMPPCP, keep_p2 = _filter_rows(PosiMPPCP[:, SubSupPtr2 - 1])
    NewVarM = VarM2[keep_p2]

    NewCoPM = CoPM1[:, SubSupPtr2 - 1] - CoPM2[:, SubSupPtr2 - 1]
    NewCoPMBound = sp.csc_matrix((CoPM1.shape[0], 0))
    tar_cop = (np.asarray(NewCoPM.getnnz(axis=1)).ravel()
               + np.asarray(NewCoPMBound.getnnz(axis=1)).ravel()) == 6
    bound_cop = np.zeros(CoPM1.shape[0])
    NewCoPM = NewCoPM[tar_cop]
    NewCoPMBound = bound_cop[tar_cop]
    NewCoPEstDepth = CoPEstDepth[:tar_cop.size][tar_cop]

    NewHoriStickM = (HoriStickM_i[:, SubSupPtr2 - 1]
                     - HoriStickM_j[:, SubSupPtr2 - 1])
    NewVertStickM = (VertStickM_i[:, SubSupPtr2 - 1]
                     - VertStickM_j[:, SubSupPtr2 - 1])
    NewHoriStickMBound = sp.csc_matrix((HoriStickM_i.shape[0], 0))
    NewVertStickMBound = sp.csc_matrix((VertStickM_i.shape[0], 0))
    tar_h = (np.asarray(NewHoriStickM.getnnz(axis=1)).ravel()
             + np.asarray(NewHoriStickMBound.getnnz(axis=1)).ravel()) == 6
    tar_v = (np.asarray(NewVertStickM.getnnz(axis=1)).ravel()
             + np.asarray(NewVertStickMBound.getnnz(axis=1)).ravel()) == 6
    bound_h = np.zeros(HoriStickM_i.shape[0])
    bound_v = np.zeros(VertStickM_i.shape[0])
    NewHoriStickM = NewHoriStickM[tar_h]
    NewVertStickM = NewVertStickM[tar_v]
    NewEstDepHoriStick = EstDepHoriStick[tar_h]
    NewEstDepVertStick = EstDepVertStick[tar_v]
    NewWeightHoriNeighborStitch = WeightHoriNeighborStitch[tar_h]
    NewWeightVertNeighborStitch = WeightVertNeighborStitch[tar_v]
    NewHoriStickMBound = bound_h[tar_h]
    NewVertStickMBound = bound_v[tar_v]

    ivert = np.intersect1d(indexVertical, SubSupPtr2)            # 1 基
    vert_positions = SubSup2Para[NuSup[(ivert + 1) // 3 - 1]] * 3 - 1
    NonVertPtr = np.setdiff1d(np.arange(1, 3 * NuSubSupSize + 1),
                              vert_positions)
    YNoComingBack = YPointer[Sup2Para[SubSup2] - 1].copy()
    v_idx = SubSup2Para[NuSup[(ivert + 1) // 3 - 1]] - 1
    YNoComingBack = np.delete(YNoComingBack, v_idx)
    YCompMask = np.zeros(3 * NuSubSupSize)
    YCompMask[np.arange(1, 3 * NuSubSupSize, 3)] = 1
    YCompMask = YCompMask[NonVertPtr - 1]
    XCompMask = np.zeros(3 * NuSubSupSize)
    igx = np.intersect1d(indexGroundX, SubSupPtr2)
    XCompMask[SubSup2Para[NuSup[(igx + 2) // 3 - 1]] * 3 - 3] = 1
    XCompMask = XCompMask[NonVertPtr - 1]
    ZCompMask = np.zeros(3 * NuSubSupSize)
    igz = np.intersect1d(indexGroundZ, SubSupPtr2)
    ZCompMask[SubSup2Para[NuSup[igz // 3 - 1]] * 3 - 1] = 1
    ZCompMask = ZCompMask[NonVertPtr - 1]
    GroundMask = np.intersect1d(groundParaInd, SubSupPtr2[2::3] // 3)

    dX = XCompMask.astype(np.float64).copy()
    gx_pos = np.nonzero(XCompMask)[0]
    if gx_pos.size:
        dX[gx_pos] = 1.0 / normPara[GroundMask - 1]
    tempGroundX = sp.diags(dX).tocsr()
    keep_gx = np.asarray(dX != 0).ravel()
    tempGroundX = tempGroundX[keep_gx]
    dZ = ZCompMask.astype(np.float64).copy()
    gz_pos = np.nonzero(ZCompMask)[0]
    if gz_pos.size:
        dZ[gz_pos] = 1.0 / normPara[GroundMask - 1]
    tempGroundZ = sp.diags(dZ).tocsr()
    keep_gz = np.asarray(dZ != 0).ravel()
    tempGroundZ = tempGroundZ[keep_gz]

    A2_blocks = [
        sp.diags(1.0 / np.exp(np.abs(NewVarM) / BandWith)) @ NewPosiMPPCP[:, NonVertPtr - 1],
        sp.diags(NewCoPEstDepth * Center) @ NewCoPM[:, NonVertPtr - 1],
        sp.diags(NewEstDepHoriStick * NewWeightHoriNeighborStitch) @ NewHoriStickM[:, NonVertPtr - 1],
        sp.diags(NewEstDepVertStick * NewWeightVertNeighborStitch) @ NewVertStickM[:, NonVertPtr - 1],
        tempGroundX, tempGroundZ,
    ]
    b2_blocks = [
        1.0 / np.exp(np.abs(NewVarM) / BandWith),
        -Center * NewCoPMBound * NewCoPEstDepth,
        -NewHoriStickMBound * NewEstDepHoriStick * NewWeightHoriNeighborStitch,
        -NewVertStickMBound * NewEstDepVertStick * NewWeightVertNeighborStitch,
        np.zeros(tempGroundX.shape[0]),
        np.zeros(tempGroundZ.shape[0]),
    ]
    if PosiTriM.shape[0] > 0:
        A2_blocks.insert(1, sp.diags(tri_wei) @ PosiTriM[:, NonVertPtr - 1])
        b2_blocks.insert(1, tri_wei)
    A2 = sp.vstack(A2_blocks).tocsc()
    b2 = np.concatenate(b2_blocks)

    tempv = YCompMask.copy()
    tempv[YCompMask == 1] = YNoComingBack
    tempM2 = sp.diags(tempv).tocsr()
    keep_t2 = np.asarray(tempM2.getnnz(axis=1) > 0).ravel()
    tempM2 = tempM2[keep_t2]
    S2 = sp.vstack([tempM2,
                    NewRayAllM[:, NonVertPtr - 1],
                    -NewRayAllM[:, NonVertPtr - 1]]).tocsc()
    inq2 = np.concatenate([
        np.zeros(tempM2.shape[0]),
        np.full(NewRayAllM.shape[0], -1.0 / ClosestDist),
        np.full(NewRayAllM.shape[0], 1.0 / FarestDist),
    ])

    ptry = np.zeros(3 * NuSubSupSize, dtype=bool)
    ptry[np.arange(1, 3 * NuSubSupSize, 3)] = True
    ptry = ptry[NonVertPtr - 1]
    ptrz = np.zeros(3 * NuSubSupSize, dtype=bool)
    ptrz[np.arange(2, 3 * NuSubSupSize, 3)] = True
    ptrz = ptrz[NonVertPtr - 1]
    Dist_Start = tempM2.shape[0] + 1
    Para2 = dict(ClosestDist=ClosestDist, FarestDist=FarestDist,
                 ptry=ptry, ptrz=ptrz, Dist_Start=Dist_Start)
    _dbg_dump('dbg_py_step2', A=A2.toarray(), b=b2, S=S2.toarray(), inq=inq2,
              SubSupPtr=SubSupPtr2, NonVertPtr=NonVertPtr,
              NewPosiMPPCP=NewPosiMPPCP.toarray(),
              NewCoPM=NewCoPM.toarray(),
              NewHoriStickM=NewHoriStickM.toarray(),
              NewVertStickM=NewVertStickM.toarray(),
              NewRayAllM=NewRayAllM.toarray(), NewCoPMBound=NewCoPMBound,
              NewHoriStickMBound=NewHoriStickMBound,
              NewVertStickMBound=NewVertStickMBound,
              NewCoPEstDepth=NewCoPEstDepth,
              NewEstDepHoriStick=NewEstDepHoriStick,
              NewEstDepVertStick=NewEstDepVertStick,
              NewWeightHoriNeighborStitch=NewWeightHoriNeighborStitch,
              NewWeightVertNeighborStitch=NewWeightVertNeighborStitch)
    x2, alfa2, status2 = sigmoid_log_barrier_solver(Para2, A2, b2, S2, inq2, 0)
    if np.any(S2 @ x2 + inq2 > 0):
        print('Inequality not satisfied (第 2 轮)')
    elif status2 == 2:
        print('     : 第 2 轮优化成功 (alfa=%.3f)' % alfa2)

    tempPara = np.zeros(3 * NuSubSupSize)
    tempPara[NonVertPtr - 1] = x2
    PlanePara2[SubSupPtr2 - 1] = tempPara
    PlaneParaM2 = PlanePara2.reshape(3, NuSupSize, order='F')

    FitDepth = np.full(N, FarestDist)
    planes2 = PlaneParaM2[:, Sup2Para[sup_expand_flat[sel]] - 1]
    FitDepth[sel] = 1.0 / np.sum(planes2 * rays_sel, axis=0)
    FitDepth = FitDepth.reshape(V, H, order='F')

    if return_info:
        return FitDepth, dict(
            PlanePara=PlaneParaM2,
            Sup2Para=Sup2Para,
            SupExpand=SupExpand,
            maskSkyEroded=maskSkyEroded,
            Ray=Ray,
            RayOri=RayOri,
        )
    return FitDepth
