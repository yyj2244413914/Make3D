# -*- coding: utf-8 -*-
"""MultiScalAnalyze 移植：多尺度分割 → 每超像素的多数标签表。

对应：Inference/MultiScalAnalyze.m
"""
import numpy as np

__all__ = ['multiscale_analyze']


def multiscale_analyze(sup, multisup):
    """→ (NuSupSize, 15)：列 0 = 超像素标签，列 1..14 = 14 张多尺度图的众数。

    multisup: (14, 55, 305)，顺序 = Sup{2}, TextSup{1,1}, TextSup{1,2}, ...
    """
    labels = np.unique(sup)
    labels = labels[labels != 0]
    flat = multisup.reshape(multisup.shape[0], -1, order='F')
    table = np.zeros((labels.size, 1 + flat.shape[0]), dtype=np.int64)
    table[:, 0] = labels
    sup_f = sup.ravel(order='F')
    for k, i in enumerate(labels):
        sub = flat[:, sup_f == i]                    # 14 x K
        for r in range(flat.shape[0]):
            counts = np.bincount(sub[r])
            table[k, r + 1] = int(np.argmax(counts))  # 平手取最小 = 原版 mode
    return table
