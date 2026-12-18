# -*- coding: utf-8 -*-
"""超像素分割、纹理特征、形状特征 —— 与 MATLAB 原版 1:1 对齐。

对应文件：
  Features/gen_Sup_efficient.m              （3 尺度超像素）
  Features/premergAllsuperpixel_efficient.m （小超像素合并 + 邻接表）
  Features/GenTextureFeature_InnerMulSup.m  （纹理特征 102 维 + 地面特征 + sup 列）
  Features/AbsFeatureGenMex_MemoryEfficient.m + makeSubSupMaskNew2.m + analysesupinpatch.m
  Features/SparseAverageSample2DOptimized.cpp （窗口均值 mex）
  Features/f_sup_old.m                      （13 维形状特征）
  Features/genFeaVectorNew.m                （特征向量组装，5 邻域）
"""
import warnings

import numpy as np

from . import utils
from .filters import filter_banks

__all__ = ['gen_sups', 'premerge', 'texture_features', 'shape_features',
           'gen_fea_vector', 'clean_sup_sky']


def _mround(x):
    """MATLAB round()：四舍五入（0.5 远离零）。"""
    return int(np.floor(x + 0.5))


# ===========================================================================
# 超像素（Felzenszwalb 图割，与 segmentImgOpt mex 同一算法）
# ===========================================================================
def _segment(img, sigma, k, min_size):
    from skimage.segmentation import felzenszwalb
    lab = felzenszwalb(img, scale=k, sigma=sigma, min_size=int(min_size))
    return lab.astype(np.int64) + 1  # mex 输出 +1 → 标签从 1 开始


def _reindex(labels):
    """对应 unique + SparseIndex 重映射：标签按升序映射到 1..N。"""
    uniq = np.unique(labels)
    table = np.zeros(int(labels.max()) + 1, dtype=np.int64)
    table[uniq] = np.arange(1, len(uniq) + 1)
    return table[labels]


def premerge(im, small_thre=5):
    """premergAllsuperpixel_efficient 的移植。

    对每个标签的 4 连通分量：保留主分量，其余（或全部，当主分量 <= small_thre 像素）
    用膨胀环上出现最多的标签替换；随后构建邻接表并合并「只有一个邻居」的超像素。
    返回 (im, SupNeighborTable)，table 尺寸 (max_label+1)²，对称。
    """
    im = im.copy()
    H, W = im.shape
    oct_se = utils.strel_octagon(3)

    for i in np.unique(im):
        temp = (im == i)
        L, num = utils.bwlabel4(temp)
        if num == 0:
            continue
        valid = L[L != 0]
        main_piece = utils.matlab_mode(valid)          # 主分量的编号
        main_count = int(np.count_nonzero(L == main_piece))
        if main_count > small_thre:
            merg = [k for k in range(1, num + 1) if k != main_piece]
        else:
            merg = list(range(1, num + 1))
        for k in merg:
            mask = L == k
            dilated = utils.imdilate(mask, oct_se)
            dilated[mask] = False
            if not dilated.any():
                continue
            im[mask] = utils.matlab_mode(im[dilated])

    # 邻接表（4 连通：右 + 下）
    max_idx = int(im.max())
    table = np.zeros((max_idx + 1, max_idx + 1), dtype=np.int64)
    for p in range((W - 1) * H):
        a = int(im.ravel(order='F')[p])
        b = int(im.ravel(order='F')[p + H])
        table[a, b] = 1
        table[b, a] = 1
        if p % H != H - 1:  # 不在列的最后一行 → 下一行同列
            c = int(im.ravel(order='F')[p + 1])
            table[a, c] = 1
            table[c, a] = 1

    # 只有一个邻居的标签并入其邻居
    single = np.where(table.sum(axis=1) == 1)[0]
    for i in single:
        if not (im == i).any():
            continue
        nb = int(np.where(table[i])[0][0])
        im[im == i] = nb
        table[i, :] = 0
        table[:, i] = 0
    return im, table


def gen_sups(img, D):
    """gen_Sup_efficient 的移植。

    img: uint8 HxWx3 → (MedSup[900x1200 或更小], Sup1, Sup2, Sup3, SupNeighborTable)
    Sup1 为 premerge 后的 55x305；Sup2/Sup3 为 reindex 后的 55x305。
    """
    H, W = img.shape[:2]
    if H * W > D['SegVertYSize'] * D['SegHoriXSize']:
        img_seg = utils.imresize(img, (D['SegVertYSize'] + 4, D['SegHoriXSize'] + 4),
                                 'nearest')
    else:
        D['SegVertYSize'] = H - 4
        D['SegHoriXSize'] = W - 4
        img_seg = img

    med_sup = None
    sups = []
    table = None
    for j, s in enumerate(utils.SEG_SCALES):
        a = _segment(img_seg, D['sigm'] * s, D['k'] * s, D['minp'] * s)
        a = a[2:-2, 2:-2]  # 去掉边缘 2 行 2 列（mex 边界误差）
        if j == 0:
            med_sup = _reindex(a)
            sup1 = utils.imresize_labels(med_sup, (D['VertYNuDepth'], D['HoriXNuDepth']))
            sup1, table = premerge(sup1, D['SmallThre'])
            sups.append(sup1)
        else:
            a2 = utils.imresize_labels(a, (D['VertYNuDepth'], D['HoriXNuDepth']))
            sups.append(_reindex(a2))
    return med_sup, sups[0], sups[1], sups[2], table


def clean_sup_sky(D, sup, mask_sky, table):
    """CleanedSupNew 移植 → (Sup, SupOri, SupNeighborTable)。

    1) 超像素中超过一半是天空 → 天空候选；
    2) 候选的邻居里至少有一个天空候选 → 整块置 0（天空）并清邻接表；
    3) 天空膨胀带内的小超像素（<10 像素）并入膨胀环众数标签或置 0。
    """
    sup = sup.copy()
    table = table.copy()

    # 1) sky candidates
    sky_candidates = np.unique(sup[mask_sky])
    temp_candidates = sky_candidates.copy()
    for i in temp_candidates:
        mask = sup == i
        if mask[mask_sky].sum() / mask.sum() <= 0.5:
            sky_candidates = sky_candidates[sky_candidates != i]

    # 2) at least one neighbor is sky candidate
    temp_table = table.copy()
    for i in sky_candidates:
        mask = sup == i
        nei = np.nonzero(temp_table[i])[0]
        nei = nei[nei != i]
        if np.isin(nei, sky_candidates).any():
            sup[mask] = 0
            table[i, :] = 0
            table[:, i] = 0
    mask_sky2 = sup == 0

    sup_ori = sup.copy()

    # 3) small sup near sky
    thre_small = 10
    mask_sky_dilate = utils.imdilate(mask_sky2, utils.strel_disk(5))
    small_near_sky = np.setdiff1d(sup[mask_sky_dilate], 0)
    if small_near_sky.size:
        se = utils.strel_disk(3)
        for i in small_near_sky:
            mask = sup == i
            if mask.sum() < thre_small:
                mask_dilate = utils.imdilate(mask, se)
                mask_dilate[mask] = False
                mask_dilate[mask_sky2] = False
                if mask_dilate.any():
                    target = utils.matlab_mode(sup[mask_dilate])
                    if np.isnan(target):
                        sup[mask] = 0
                        table[i, :] = 0
                        table[:, i] = 0
                    else:
                        sup[mask] = int(target)
                        table[int(target), :] = (table[int(target), :]
                                                 + table[i, :])
                        table[:, int(target)] = (table[:, int(target)]
                                                 + table[:, i])
                        table[i, :] = 0
                        table[:, i] = 0
                else:  # mode([]) == NaN → 置 0
                    sup[mask] = 0
                    table[i, :] = 0
                    table[:, i] = 0
    return sup, sup_ori, table


# ===========================================================================
# 纹理特征（GenTextureFeature_InnerMulSup + AbsFeatureGen + 两个 mex 逻辑）
# ===========================================================================
def _analysesupinpatch(patch, guess=0):
    flat = patch.ravel()
    if guess != 0 and np.count_nonzero(flat == guess) > flat.size / 2:
        return int(guess)
    uniq, counts = np.unique(flat, return_counts=True)
    for u, c in zip(uniq, counts):      # MATLAB 按升序遍历，第一个 > 半数即返回
        if c > flat.size / 2:
            return int(u)
    return int(uniq[np.argmax(counts)])


def _build_block_mask(hi_sup, small_sup, j0, k0):
    """makeSubSupMaskNew2 + analysesupinpatch 的移植。

    返回 (mask[1704x2272 bool], Yc, Xc, pm[55x305 bool])。Yc/Xc 为 1 索引中心坐标。
    """
    H, W = hi_sup.shape
    mask = np.zeros((H, W), dtype=bool)
    pm = np.zeros((55, 305), dtype=bool)
    Yc, Xc = [], []

    rH = (1704.0 / 55.0) / 2.0     # ratioh(4)/2
    rW = (2272.0 / 305.0) / 2.0    # ratioh(3)/2
    hight1, hight2 = 15, 14        # round((30-1)/2), 30-1-15
    width1, width2 = 18, 18        # round((37-1)/2), 37-1-18

    for jj in range(j0 - 5, 305 + 5 + 1, 5):          # j0-5 : 5 : 310
        for ii in range(k0 - 1, 55 + 1 + 1, 1):       # k0-1 : 1 : 56
            centerY = int(np.ceil(rH * (2 * ii - 1)))
            centerX = int(np.ceil(rW * (2 * jj - 1)))
            # MATLAB 1 索引: 行 [min(max(cy-hight2,1),H), max(min(cy+hight1,H),1)] 含端点
            # → 0 索引切片 [r0, r1)
            r0 = min(max(centerY - hight2, 1), H) - 1
            r1 = max(min(centerY + hight1, H), 1)
            c0 = min(max(centerX - width2, 1), W) - 1
            c1 = max(min(centerX + width1, W), 1)
            patch = hi_sup[r0:r1, c0:c1]
            if 1 <= jj <= 305 and 1 <= ii <= 55:
                dom = _analysesupinpatch(patch, int(small_sup[ii - 1, jj - 1]))
                Yc.append(centerY)
                Xc.append(centerX)
                pm[ii - 1, jj - 1] = True
            else:
                dom = _analysesupinpatch(patch)
            mask[r0:r1, c0:c1] = (patch == dom)
    return mask, Yc, Xc, pm


def _integral(ch):
    ii = np.zeros((ch.shape[0] + 1, ch.shape[1] + 1), dtype=np.float64)
    ii[1:, 1:] = ch
    np.cumsum(ii, axis=0, out=ii)
    np.cumsum(ii, axis=1, out=ii)
    return ii


def _window_bounds(Yc, Xc, m, n, rS, cS):
    """mex 的窗口边界（0 索引切片 [rs:re, cs:ce]）。Yc/Xc 为 1 索引中心。"""
    rSby2 = int(rS) // 2
    cSby2 = int(cS) // 2
    rs = np.maximum(Yc - 1 - rSby2, 0)
    re = np.minimum(Yc - 1 - rSby2 + rS, m)
    cs = np.maximum(Xc - 1 - cSby2, 0)
    ce = np.minimum(Xc - 1 - cSby2 + cS, n)
    return rs, re, cs, ce


def _window_average_grid(ch, Yc, Xc, rS, cS):
    """mask 全 1 的窗口均值（scales 2/3 用）。ch: m x n。"""
    m, n = ch.shape
    rs, re, cs, ce = _window_bounds(Yc, Xc, m, n, rS, cS)
    ii = _integral(ch)
    sums = ii[re, ce] - ii[rs, ce] - ii[re, cs] + ii[rs, cs]
    counts = (re - rs).astype(np.float64) * (ce - cs).astype(np.float64)
    return sums / counts


def _window_average_masked(ch, mask, Yc, Xc, rS, cS):
    """窗口内 mask 非零处的均值（scale 1 用）。"""
    m, n = ch.shape
    rs, re, cs, ce = _window_bounds(Yc, Xc, m, n, rS, cS)
    ii_cm = _integral(ch * mask)
    ii_mk = _integral(mask.astype(np.float64))
    sums = ii_cm[re, ce] - ii_cm[rs, ce] - ii_cm[re, cs] + ii_cm[rs, cs]
    counts = ii_mk[re, ce] - ii_mk[rs, ce] - ii_mk[re, cs] + ii_mk[rs, cs]
    out = np.divide(sums, counts, out=np.full_like(sums, np.nan), where=counts > 0)
    if np.isnan(out).any():
        warnings.warn('窗口内 mask 全零（mex 原版会报错），该点特征置 nan。')
    return out


def _abs_features(D, H2, small_sup, hi_sup, sup_mask_flag, feamax, f_ind):
    """AbsFeatureGenMex_MemoryEfficient 的移植。

    H2: m x n（一帧滤波响应，已平方）。返回 (N x 17) 与更新后的 f_ind（0 索引）。
    """
    N = D['VertYNuDepth'] * D['HoriXNuDepth']
    m, n = H2.shape[:2]
    f = np.zeros((N, 17), dtype=np.float64)

    if sup_mask_flag:
        # ratio(1)=floor(2272/61)=37, ratio(2)=floor(1704/55)=30
        nu_mask = [int(np.ceil(D['HoriXNuDepth'] / D['HoriXNuPatch'])),
                   int(np.ceil(D['VertYNuDepth'] / D['VertYNuPatch']))]
        f_ind_base = f_ind          # mex 原版：每个 (j,k) 块都从 fInd 重新开始，共只前进 17
        for j0 in range(1, nu_mask[0] + 1):
            for k0 in range(1, nu_mask[1] + 1):
                mask, Yc, Xc, pm = _build_block_mask(hi_sup, small_sup, j0, k0)
                Yc = np.asarray(Yc, dtype=np.int64)
                Xc = np.asarray(Xc, dtype=np.int64)
                pm_idx = np.nonzero(pm.ravel(order='F'))[0]
                for mm in range(17):
                    avg = _window_average_masked(H2[..., mm], mask, Yc, Xc, 30, 37)
                    f[pm_idx, mm] = avg / feamax[f_ind_base + mm]
        f_ind = f_ind_base + 17
    else:
        DGSY = m / D['VertYNuDepth']
        DGSX = n / D['HoriXNuDepth']
        # X = ceil(0.5*DGSX : DGSX : n), Y = ceil(0.5*DGSY : DGSY : m)
        X = np.ceil(np.arange(0.5 * DGSX, n + 1e-9, DGSX)).astype(np.int64)
        Y = np.ceil(np.arange(0.5 * DGSY, m + 1e-9, DGSY)).astype(np.int64)
        X = np.clip(X[:D['HoriXNuDepth']], 1, n)
        Y = np.clip(Y[:D['VertYNuDepth']], 1, m)
        if X.size != D['HoriXNuDepth'] or Y.size != D['VertYNuDepth']:
            raise RuntimeError('网格点数量异常: X=%d Y=%d' % (X.size, Y.size))
        Yc = np.tile(Y, D['HoriXNuDepth'])     # 列优先：Yc[p] = Y[p % 55]
        Xc = np.repeat(X, D['VertYNuDepth'])   # 列优先：Xc[p] = X[p // 55]
        for mm in range(17):
            f[:, mm] = _window_average_grid(H2[..., mm], Yc, Xc, 30, 37) / feamax[f_ind]
            f_ind += 1
    return f, f_ind


def _ground_feature(D, sup2):
    """GenTextureFeature_InnerMulSup 末尾的 GroundVertEdge 特征（16775,）。"""
    a, b = D['a_default'], D['b_default']
    ox, oy = D['Ox_default'], D['Oy_default']
    Xg, Yg = np.meshgrid(np.arange(1, 306), np.arange(55, 0, -1))
    rx = a * ((Xg - 0.5) / 305.0 - ox)
    ry = b * ((Yg - 0.5) / 55.0 - oy)
    rz = np.ones_like(rx)
    Rz = rz / np.sqrt(rx ** 2 + ry ** 2 + rz ** 2)

    big_sup = utils.imresize_labels(sup2, (55, 305))
    half = 55 // 2
    ground_mask = np.zeros((55, 305), dtype=bool)
    ground_mask[half:, :] = True
    ground_idx = np.unique(big_sup[ground_mask])

    gv = np.full((55, 305), 1.0 - (55.0 - 1.0) / 55.0)      # 默认 1/55
    for j in range(305):
        col = big_sup[:, j]
        gm = np.isin(col, ground_idx)
        rows = np.nonzero(gm)[0]
        if rows.size:
            min_row = rows.min() + 1                          # 1 索引
            gv[min_row:, j] = 1.0 - np.arange(min_row + 1, 56) / 55.0
            gv[:min_row, j] = 1.0 - min_row / 55.0
    gv = gv / Rz

    B = np.tile(np.arange(55, 0, -1)[:, None] / 55.0, (1, 305)) / Rz
    feat = np.minimum(gv, B)
    return feat.ravel(order='F')


def texture_features(D, img, sup2, sup1, med_sup, feamax, normalize=True):
    """GenTextureFeature_InnerMulSup 的移植 → (Abs, TextSup)。

    Abs: (16775, 104)。第 1 列 = 超像素索引；2..103 = 3 尺度 x 34 滤波特征
    （H2/H4）；第 104 列 = 地面特征。
    TextSup: 6x2 子超像素图（MRF 用，在 i==2 尺度处按原版生成）。
    """
    from .textsup import gen_textsup

    feamax = utils.normalize_feamax(feamax, normalize)
    N = D['VertYNuDepth'] * D['HoriXNuDepth']
    Abs = np.zeros((N, 102), dtype=np.float64)
    text_sup = None

    hi_sup = utils.imresize_labels(med_sup, (D['TrainVerYSize'], D['TrainHoriXSize']))

    img_c = img
    if img_c.shape[:2] != (D['TrainVerYSize'], D['TrainHoriXSize']):
        img_c = utils.imresize(img_c, (D['TrainVerYSize'], D['TrainHoriXSize']),
                               'bilinear')

    f_ind = 1  # 0 索引：特征除以 FeaMax[1..102]
    for i in range(3):
        H2 = filter_banks(img_c)                                   # 1704x2272 / 568x757 / 189x252
        if i == 1:                                                 # 原版在 i==2 时生成
            text_sup = gen_textsup(D, H2)
        ResY = _mround(D['TrainVerYSize'] / (3 ** (i + 1)))
        ResX = _mround(D['TrainHoriXSize'] / (3 ** (i + 1)))
        img_c = utils.imresize(img_c, (ResY, ResX), 'nearest')

        H2sq = H2 ** 2
        del H2
        Abs[:, 34 * i:34 * i + 17], f_ind = _abs_features(
            D, H2sq, sup1, hi_sup, (i == 0), feamax, f_ind)
        H2f = H2sq ** 2
        del H2sq
        Abs[:, 34 * i + 17:34 * i + 34], f_ind = _abs_features(
            D, H2f, sup1, hi_sup, (i == 0), feamax, f_ind)
        del H2f

    Abs = np.concatenate([Abs, _ground_feature(D, sup2)[:, None]], axis=1)   # 103 列
    Abs = np.concatenate([sup1.ravel(order='F')[:, None], Abs], axis=1)      # 104 列
    return Abs, text_sup


# ===========================================================================
# 形状特征（f_sup_old.m，13 维）
# ===========================================================================
def shape_features(D, small_sup, med_sup, table, sfeamax):
    """f_sup_old 的移植 → (max_label+1, 13)，行 0 恒零。

    SFeaMax 用法（与 MATLAB 完全一致，注意第 5 个被重复使用）：
      f0←s[0]; f1,f2←s[1],s[2]; f3,f4←s[3],s[4]; f5..f8←s[4],s[5],s[6],s[7];
      f9←s[8]; f10,f11←s[9]; f12←s[10]
    NormalizeFlag=1 时先做 SFeaMax = 10.^floor(log10(SFeaMax))（官方行为）。
    """
    sfeamax = 10.0 ** np.floor(np.log10(sfeamax))
    yn, xn = med_sup.shape
    labels = np.unique(small_sup)
    max_label = int(med_sup.max())
    F = np.zeros((max_label + 1, 13), dtype=np.float64)

    # 特征 1 = Hist/sum(Hist)/SFeaMax(1)，Hist 是 histc(sup(:), NuSup) 的结果：
    # 末箱包含所有 >= NuSup(end) 的标签；小于 NuSup(1) 的不计数（分母 = 实际计入总数）。
    counts = np.bincount(med_sup.ravel(), minlength=max_label + 1)
    hist = counts[labels].astype(np.float64)
    if labels.size:
        hist[-1] += counts[labels[-1] + 1:].sum()
    total = counts[labels[0]:].sum() if labels.size else 1.0

    for k, i in enumerate(labels):
        mask = med_sup == i
        ys, xs = np.nonzero(mask)
        if ys.size == 0:
            continue
        y1 = ys.astype(np.float64) + 1.0
        x1 = xs.astype(np.float64) + 1.0
        y50 = np.percentile(y1, 50) / yn
        x50 = np.percentile(x1, 50) / xn
        f = np.zeros(13)
        f[0] = (hist[k] / total) / sfeamax[0]
        f[1] = x50 / sfeamax[1]
        f[2] = y50 / sfeamax[2]
        f[3] = x50 ** 2 / sfeamax[3]
        f[4] = y50 ** 2 / sfeamax[4]
        f[5] = (np.percentile(x1, 10) / xn) / sfeamax[4]   # 原版复用 sfeamax(5)
        f[6] = (np.percentile(y1, 10) / yn) / sfeamax[5]
        f[7] = (np.percentile(x1, 90) / xn) / sfeamax[6]
        f[8] = (np.percentile(y1, 90) / yn) / sfeamax[7]
        f[9] = table[int(i)].sum() / sfeamax[8]
        # 主方向 / 离心率
        xx = x1 / xn
        yy = y1 / yn
        C = np.cov(xx, yy)
        w, v = np.linalg.eigh(C)          # 升序特征值，与 MATLAB eig 一致
        idx = int(np.argmax(np.abs(w)))
        ta = v[:, idx] * np.sign(w[idx])
        f[10] = np.sqrt(np.abs(w[0])) / sfeamax[9]
        f[11] = np.sqrt(np.abs(w[1])) / sfeamax[9]
        f[12] = np.arccos(np.clip(ta[0], -1.0, 1.0)) / sfeamax[10]
        F[int(i)] = f
    return F


# ===========================================================================
# 特征向量组装（genFeaVectorNew.m）
# ===========================================================================
def _conv2_quirk_fsup(a):
    """conv2(a, [0.25;0.25;0.25;0.25], 'same')（沿第 1 维）：超像素特征段的怪癖处理。"""
    from scipy.signal import convolve2d
    return convolve2d(a, np.array([[0.25], [0.25], [0.25], [0.25]]), mode='same')


def _conv2_quirk_tex(a):
    """conv2(f(idx,cols), [0.25;0.25;0.25;0.25], 'same')' —— MATLAB 沿「点」维平滑，
    对应到转置后的 blk(特征 x 点) 就是 1x4 核沿第 2 维。"""
    from scipy.signal import convolve2d
    return convolve2d(a, np.array([[0.25, 0.25, 0.25, 0.25]]), mode='same')


def gen_fea_vector(f, fsup, VList, HList, near=1):
    """genFeaVectorNew 的移植。

    f: (16775, 104)；fsup: (max_label+1, 13) 或 None；
    VList/HList: 1 索引的行/列列表。返回 (524, npoints) —— 列即点（列优先序）。
    """
    V = np.asarray(VList, dtype=np.int64)
    H = np.asarray(HList, dtype=np.int64)
    shifts = [(0, 0), (-1, 0), (1, 0), (0, -1), (0, 1)]   # (列偏移, 行偏移)
    fea = []

    def _sample(sc, sr):
        X = np.clip(H + sc, 1, 305)
        Y = np.clip(V + sr, 1, 55)
        Xg, Yg = np.meshgrid(X, Y)
        # MATLAB 的 maskNeibor(:) 是列优先（sub2ind 顺序），必须 order='F'
        idx = ((Xg - 1) * 55 + (Yg - 1)).ravel(order='F')
        return idx, Xg.shape

    def _quirk(l_idx):
        """原版怪癖：批次所有行平移后都落在上边界(l=4)或下边界(l=5)时做卷积。"""
        if l_idx == 4:
            return bool(np.all(np.clip(V + shifts[l_idx - 1][1], 1, 55) == 1))
        if l_idx == 5:
            return bool(np.all(np.clip(V + shifts[l_idx - 1][1], 1, 55) == 55))
        return False

    # 1) 超像素特征（13 维）
    if fsup is not None:
        idx, _ = _sample(0, 0)
        sup_idx = f[idx, 0].astype(np.int64)
        blk = fsup[sup_idx, :].T                       # 13 x n
        if _quirk(1):
            blk = _conv2_quirk_fsup(blk)
        fea.append(blk)

    # 2) 高分辨率纹理（列 2..35）
    for l in range(1, 6):
        sc, sr = shifts[l - 1]
        idx, _ = _sample(sc, sr)
        blk = f[idx, 1:35].T
        if _quirk(l):
            blk = _conv2_quirk_tex(blk)
        fea.append(blk)

    # 3) 中分辨率（列 36..69）
    if near != 1:
        shifts3 = [(s[0] * 3, s[1] * 3) for s in shifts]
    else:
        shifts3 = shifts
    for l in range(1, 6):
        sc, sr = shifts3[l - 1]
        idx, _ = _sample(sc, sr)
        blk = f[idx, 35:69].T
        if _quirk(l):
            blk = _conv2_quirk_tex(blk)
        fea.append(blk)

    # 4) 低分辨率（列 70..103）
    shifts9 = shifts if near == 1 else [(s[0] * 9, s[1] * 9) for s in shifts]
    for l in range(1, 6):
        sc, sr = shifts9[l - 1]
        idx, _ = _sample(sc, sr)
        blk = f[idx, 69:103].T
        if _quirk(l):
            blk = _conv2_quirk_tex(blk)
        fea.append(blk)

    # 5) 其它特征（列 104，仅中心）
    idx, _ = _sample(0, 0)
    fea.append(f[idx, 103:104].T)

    return np.vstack(fea)
