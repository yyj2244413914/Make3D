# -*- coding: utf-8 -*-
"""gen_TextSup_efficient_GlobalH2 移植：6 组特征通道 × 2 尺度的子超像素分割。

对应：Features/gen_TextSup_efficient_GlobalH2.m
H2 为第 2 尺度（568x757）的 17 通道滤波器组输出（未平方）。
"""
import numpy as np

from . import utils
from .features import _segment, _reindex

__all__ = ['gen_textsup']

# gen_TextSup_efficient_GlobalH2.m 中的 6 组 3 通道选择（1 基 → 0 基）
PICK = np.array([[1, 10, 11],
                 [1, 2, 5],
                 [1, 3, 7],
                 [10, 14, 17],
                 [12, 15, 13],
                 [10, 10, 11]]) - 1
SCALE_SIGM = [1.0, 1.6]
SCALE_K = [1.6, 3.0]
SCALE_MINV = [1.0, 3.0]


def gen_textsup(D, H2):
    """→ TextSup[6][2]，每个为 55x305 标签图（升序重编号）。"""
    H, W, _ = H2.shape
    if H * W > D['SegVertYSize'] * D['SegHoriXSize']:
        H2 = utils.imresize(H2, (D['SegVertYSize'] + 4, D['SegHoriXSize'] + 4),
                            'nearest')
    temp = H2.max(axis=(0, 1))                       # max(max(H2,[],1),[],2)
    H2n = H2 / temp

    text_sup = [[None, None] for _ in range(6)]
    for m in range(6):
        img = H2n[:, :, PICK[m]]
        for j in range(2):
            a = _segment(np.floor(img * 255.0 + 0.5).astype(np.uint8),
                         D['sigm'] * SCALE_SIGM[j],
                         D['k'] * SCALE_K[j],
                         D['minp'] * SCALE_MINV[j])
            a = a[1:-2, 1:-2]                        # MATLAB: a(2:(end-2), 2:(end-2))
            a = utils.imresize_labels(a, (D['VertYNuDepth'], D['HoriXNuDepth']))
            text_sup[m][j] = _reindex(a)
    return text_sup
