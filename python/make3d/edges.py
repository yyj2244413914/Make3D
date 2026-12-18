# -*- coding: utf-8 -*-
"""edgeSegDetection 移植：LoG 边缘 + 边缘链接 + 直线段拟合。

对应文件：
  Inference/edgeSegDetection.m
  MATLAB Image Processing Toolbox: edge(I,'log',THRESH,SIGMA) + fspecial('log')
  third_party/EdgeLinkLineSegFit/{edgelink,lineseg,maxlinedev,mergeseg}.m
"""
import numpy as np

from . import utils

__all__ = ['fspecial_log', 'edge_log', 'edgelink', 'maxlinedev', 'lineseg',
           'mergeseg', 'edge_seg_detection']


# ===========================================================================
# MATLAB fspecial('log', 25, 4) 与 edge(I,'log',THRESH,SIGMA)
# ===========================================================================
def fspecial_log(size=25, sigma=4.0):
    """fspecial('log', size, sigma) 的精确移植（double 精度）。"""
    s = (size - 1) / 2
    x, y = np.meshgrid(np.arange(-s, s + 1), np.arange(-s, s + 1))
    std2 = sigma ** 2
    h = np.exp(-(x * x + y * y) / (2.0 * std2))
    h[h < np.finfo(np.float64).eps * h.max()] = 0.0
    h = h / h.sum()
    h1 = h * (x * x + y * y - 2.0 * std2) / (std2 ** 2)
    h = h1 - h1.sum() / (size * size)
    return h


def _zero_crossings(b, thresh):
    """edge.m 中 log/zerocross 分支的零交叉检测（含 b==0 的 ±0∓ 处理）。"""
    m, n = b.shape
    e = np.zeros((m, n), dtype=bool)
    rr = (slice(1, m - 1), slice(1, n - 1))          # b(2:m-1, 2:n-1)
    bsub = b[rr]
    b_c = b[1:m - 1, 1:n - 1]                        # b(rr,cc)
    b_r = b[1:m - 1, 2:n]                            # b(rr,cc+1)
    b_l = b[1:m - 1, 0:n - 2]                        # b(rr,cc-1)
    b_d = b[2:m, 1:n - 1]                            # b(rr+1,cc)
    b_u = b[0:m - 2, 1:n - 1]                        # b(rr-1,cc)

    def _mark(mask):
        ry, cx = np.nonzero(mask)                    # 子矩阵 0 基坐标
        e[ry + 1, cx + 1] = True

    _mark((b_c < 0) & (b_r > 0) & (np.abs(b_c - b_r) > thresh))   # [- +]
    _mark((b_l > 0) & (b_c < 0) & (np.abs(b_l - b_c) > thresh))   # [+ -]
    _mark((b_c < 0) & (b_d > 0) & (np.abs(b_c - b_d) > thresh))   # [- +]'
    _mark((b_u > 0) & (b_c < 0) & (np.abs(b_u - b_c) > thresh))   # [+ -]'

    rz, cz = np.nonzero(bsub == 0)
    if rz.size:
        r0 = rz + 1
        c0 = cz + 1
        zz = ((b[r0 - 1, c0] < 0) & (b[r0 + 1, c0] > 0)
              & (np.abs(b[r0 - 1, c0] - b[r0 + 1, c0]) > 2 * thresh))
        e[r0[zz], c0[zz]] = True
        zz = ((b[r0 - 1, c0] > 0) & (b[r0 + 1, c0] < 0)
              & (np.abs(b[r0 - 1, c0] - b[r0 + 1, c0]) > 2 * thresh))
        e[r0[zz], c0[zz]] = True
        zz = ((b[r0, c0 - 1] < 0) & (b[r0, c0 + 1] > 0)
              & (np.abs(b[r0, c0 - 1] - b[r0, c0 + 1]) > 2 * thresh))
        e[r0[zz], c0[zz]] = True
        zz = ((b[r0, c0 - 1] > 0) & (b[r0, c0 + 1] < 0)
              & (np.abs(b[r0, c0 - 1] - b[r0, c0 + 1]) > 2 * thresh))
        e[r0[zz], c0[zz]] = True
    return e


def edge_log(img, thresh=None, sigma=4.0):
    """MATLAB edge(img, 'log', thresh, sigma) 的移植。

    img: uint8 或 0-255 float 单通道。thresh=None 时用自动阈值
    0.75*mean(|b|)。返回 (BW, thresh)。
    注意：MATLAB imfilter 对 single 输入按 single 精度计算，这里同样用
    float32 卷积、double 累加阈值。
    """
    a = (np.asarray(img, dtype=np.float32) / 255.0)   # im2single
    fsize = int(np.ceil(sigma * 3)) * 2 + 1
    op = fspecial_log(fsize, sigma).astype(np.float32)
    op = op - op.sum() / op.size
    from scipy.ndimage import correlate
    b = correlate(a, op, mode='nearest')             # imfilter(...,'replicate')
    if thresh is None:
        thresh = 0.75 * np.abs(b).astype(np.float64).sum() / b.size
    return _zero_crossings(b, thresh), thresh


# ===========================================================================
# edgelink（Peter Kovesi，MIT 许可）
# ===========================================================================
def edgelink(im, minlength):
    """EDGELINK 移植：返回 (edgelist, edgeim)。

    edgelist: 列表，每项为 [(r,c), ...]（1 基，链式顺序）；edgeim: 带负标签图。
    """
    EDGEIM = (np.asarray(im) != 0).astype(np.float64)
    m, n = EDGEIM.shape
    _ROFF = [1, 0, -1, 0, 1, 1, -1, -1]
    _COFF = [0, 1, 0, -1, 1, -1, -1, 1]

    def nextpoint(rp, cp):
        for k in range(8):
            r = rp + _ROFF[k]
            c = cp + _COFF[k]
            if 1 <= r <= m and 1 <= c <= n and EDGEIM[r - 1, c - 1] == 1:
                return True, r, c
        return False, 0, 0

    def trackedge(rstart, cstart, edge_no):
        edgepoints = [(rstart, cstart)]
        EDGEIM[rstart - 1, cstart - 1] = -edge_no
        there, r, c = nextpoint(rstart, cstart)
        while there:
            edgepoints.append((r, c))
            EDGEIM[r - 1, c - 1] = -edge_no
            there, r, c = nextpoint(r, c)
        edgepoints = edgepoints[::-1]                # flipud
        there, r, c = nextpoint(rstart, cstart)
        while there:
            edgepoints.append((r, c))
            EDGEIM[r - 1, c - 1] = -edge_no
            there, r, c = nextpoint(r, c)
        if len(edgepoints) < minlength:
            for rr, cc in edgepoints:
                EDGEIM[rr - 1, cc - 1] = 0
            return None
        return edgepoints

    edgelist = []
    edge_no = 1
    for r in range(1, m + 1):
        for c in range(1, n + 1):
            if EDGEIM[r - 1, c - 1] == 1:
                pts = trackedge(r, c, edge_no)
                if pts is not None:
                    edgelist.append(pts)
                    edge_no += 1
    return edgelist, -EDGEIM


# ===========================================================================
# maxlinedev / lineseg / mergeseg（Peter Kovesi，MIT 许可）
# ===========================================================================
def maxlinedev(x, y):
    """MAXLINEDEV 移植：返回 (maxdev, index(1 基), D, totaldev)。"""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    npts = x.size
    if npts == 1:
        return 0.0, 1, 1.0, 0.0
    if npts == 0:
        raise ValueError('Contour of length 0')
    y1my2 = y[0] - y[-1]
    x2mx1 = x[-1] - x[0]
    C = y[-1] * x[0] - y[0] * x[-1]
    D = max(np.hypot(x[0] - x[-1], y[0] - y[-1]), 1.0)
    d = np.abs(x * y1my2 + y * x2mx1 + C) / D
    index = int(np.argmax(d)) + 1                  # MATLAB max 返回首个最大值
    return float(d[index - 1]), index, D, float((d ** 2).sum())


def lineseg(edgelist, tol, angtol=None, linkrad=None, minLineLength=20):
    """LINESEG 移植：返回 Nx4 [x1 y1 x2 y2]（列,行 像素坐标）。

    提供 angtol/linkrad 时执行 MERGESEG 合并阶段（与 MATLAB 一致）。
    """
    linelist = []
    for pts in edgelist:
        y = [p[0] for p in pts]
        x = [p[1] for p in pts]
        fst = 0
        lst = len(x) - 1
        guard = 0
        while fst < lst:
            guard += 1
            if guard > 4 * max(len(x), 1) + 4:
                raise RuntimeError(
                    'lineseg 陷入死循环（最大偏离点在段首且 > tol；'
                    'MATLAB 原版同样会死循环）')
            m, i, d, _ = maxlinedev(x[fst:lst + 1], y[fst:lst + 1])
            while m > tol:
                lst = i + fst - 1
                m, i, d, _ = maxlinedev(x[fst:lst + 1], y[fst:lst + 1])
            if d > minLineLength:
                linelist.append([x[fst], y[fst], x[lst], y[lst]])
            fst = lst
            lst = len(x) - 1
    if angtol is not None and linkrad is not None:
        linelist = mergeseg(np.asarray(linelist).reshape(-1, 4),
                            angtol, linkrad, tol)
    else:
        linelist = np.asarray(linelist).reshape(-1, 4)
    return linelist


def _compareseg(seg1, seg2, linkrad, linedevtol):
    s1p1 = seg1[0:2].copy()
    s1p2 = seg1[2:4].copy()
    s2p1 = seg2[0:2].copy()
    s2p2 = seg2[2:4].copy()
    dir1 = seg1[4:6]
    dir2 = seg2[4:6]
    cosAng = np.dot(dir1, dir2)
    if cosAng < 0:
        s2p1, s2p2 = s2p2, s2p1
    merged = False
    newseg = np.concatenate([s1p1, s2p2])
    if np.hypot(s1p2[0] - s2p1[0], s1p2[1] - s2p1[1]) < linkrad:
        rc = np.vstack([s1p1, s1p2, s2p1, s2p2])
        maxdev, _, _ = maxlinedev(rc[:, 0], rc[:, 1])[:3]
        if maxdev < linedevtol:
            merged = True
    elif np.hypot(s2p2[0] - s1p1[0], s2p2[1] - s1p1[1]) < linkrad:
        rc = np.vstack([s2p1, s2p2, s1p1, s1p2])
        maxdev, _, _ = maxlinedev(rc[:, 0], rc[:, 1])[:3]
        if maxdev < linedevtol:
            newseg = np.concatenate([s2p1, s1p2])
            merged = True
    return newseg, merged


def mergeseg(seglist, angtol, linkrad, linedevtol):
    """MERGESEG 移植：按角度排序后合并端点邻近且共线的线段。"""
    seglist = np.asarray(seglist, dtype=np.float64).reshape(-1, 4)
    nseg = seglist.shape[0]
    if nseg <= 1:
        return seglist
    seg = np.zeros((nseg, 8))
    seg[:, :4] = seglist
    seg[:, 4:6] = seg[:, 2:4] - seg[:, 0:2]
    seg[:, 6] = np.arctan2(seg[:, 5], seg[:, 4])
    neg = seg[:, 6] < 0
    seg[:, 6] = seg[:, 6] + neg * np.pi
    order = np.argsort(seg[:, 6], kind='quicksort')   # MATLAB sort 不稳定
    seg = seg[order]
    seg[:, 6] = 2.0 * seg[:, 6]
    total_segs = nseg
    for s1 in range(nseg):
        if not seg[s1, 7]:
            s2 = (s1 + 1) % nseg
            ang1 = seg[s1, 6]
            ang2 = seg[s2, 6]
            delta_sin = np.sin(ang1) * np.cos(ang2) - np.cos(ang1) * np.sin(ang2)
            delta_cos = np.cos(ang1) * np.cos(ang2) + np.sin(ang1) * np.sin(ang2)
            delta_ang = 0.5 * abs(np.arctan2(delta_sin, delta_cos))
            while s2 != s1 and delta_ang < angtol:
                if not seg[s2, 7]:
                    newseg, merged = _compareseg(seg[s1], seg[s2], linkrad,
                                                 linedevtol)
                    if merged:
                        seg[s1, :4] = newseg
                        seg[s2, 7] = 1
                        total_segs -= 1
                s2 = (s2 + 1) % nseg
                ang2 = seg[s2, 6]
                delta_sin = np.sin(ang1) * np.cos(ang2) - np.cos(ang1) * np.sin(ang2)
                delta_cos = np.cos(ang1) * np.cos(ang2) + np.sin(ang1) * np.sin(ang2)
                delta_ang = 0.5 * abs(np.arctan2(delta_sin, delta_cos))
    out = [seg[s, :4] for s in range(nseg) if not seg[s, 7]]
    return np.asarray(out).reshape(-1, 4)


# ===========================================================================
# edgeSegDetection 总体（含 Matrix2ImgCo + ImgCo2Matrix 坐标变换）
# ===========================================================================
def edge_seg_detection(img, D):
    """edgeSegDetection 移植 → seglist (N,4)，坐标为 55x305 深度图像素坐标。

    img: 已 resize 到 [SegVertYSize, SegHoriXSize] 的 uint8 RGB。
    """
    Y = utils.rgb2ycbcr(img)[..., 0]
    bw1, thresh = edge_log(Y, None, 4.0)
    bw2, _ = edge_log(Y, thresh / 4.0, 4.0)
    total = bw1 | bw2
    edgelist, _ = edgelink(total, 10)
    seglist = lineseg(edgelist, 3.0, 0.01, 3, 20)

    sl = np.asarray(seglist, dtype=np.float64).reshape(-1, 4)
    hori = np.array([D['SegHoriXSize'], D['SegVertYSize']], dtype=np.float64)
    for pair in (slice(0, 2), slice(2, 4)):
        xy = sl[:, pair]
        # Matrix2ImgCo(SegHoriXSize, SegVertYSize, ...)
        xy = (xy - 0.5) / hori
        xy[:, 1] = 1.0 - xy[:, 1]
        # ImgCo2Matrix(HoriXNuDepth, VertYNuDepth, ...)
        xy[:, 1] = 1.0 - xy[:, 1]
        xy = xy * np.array([D['HoriXNuDepth'], D['VertYNuDepth']]) + 0.5
        sl[:, pair] = xy
    return sl
