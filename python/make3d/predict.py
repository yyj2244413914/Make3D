# -*- coding: utf-8 -*-
"""深度 / 方差 / 地面天空 预测（gen_predicted.m 与 gen_predicted_GS_efficient.m 移植）。

深度与方差是 log 空间线性回归：depth = exp(w_row · [1; fea])，权重按图像行分组
（Depth.mat / Var.mat 的 thiRow / VarRow 为 525 x 55）。
地面/天空是逐行逻辑回归（GrndSkyTheta_Train400_WeiBatNu1..11.mat，每行一个权重）。
"""
import numpy as np

from .features import gen_fea_vector

__all__ = ['predict_depth_var', 'predict_ground_sky']


def _sigmoid(x):
    with np.errstate(over='ignore'):
        return 1.0 / (1.0 + np.exp(-x))


def predict_depth_var(D, f, fsup, thi_row, var_row):
    """→ (depthMap 55x305, varMap 55x305)，单位与官方一致（米）。"""
    fea = gen_fea_vector(f, fsup,
                         np.arange(1, D['VertYNuDepth'] + 1),
                         np.arange(1, D['HoriXNuDepth'] + 1),
                         near=0)                       # (524, 16775)（原版此处 near=0！）
    N = fea.shape[1]
    A = np.vstack([np.ones(N), fea])                   # (525, N)
    depth = np.zeros(N)
    var = np.zeros(N)
    for r in range(D['VertYNuDepth']):
        idx = np.arange(r, N, D['VertYNuDepth'])       # 该行所有列的点（列优先）
        depth[idx] = np.exp(A[:, idx].T @ thi_row[:, r])
        var[idx] = np.exp(A[:, idx].T @ var_row[:, r])
    return (depth.reshape(D['VertYNuDepth'], D['HoriXNuDepth'], order='F'),
            var.reshape(D['VertYNuDepth'], D['HoriXNuDepth'], order='F'))


def predict_ground_sky(D, f, fsup, gs_files):
    """→ (maskg 55x305 bool, maskSky 55x305 bool)。"""
    NuRow = D['NuRow_default']
    Wei = D['WeiBatchSize']
    batch_row = np.arange(1, NuRow + 1, Wei)
    batch_row = np.append(batch_row, NuRow + 1)
    RowskyBottom = int(np.ceil(NuRow / 2))
    PatchSkyBottom = int(np.ceil(D['VertYNuDepth'] * (1 - D['Horizon'])))

    maskG = np.zeros((D['VertYNuDepth'], D['HoriXNuDepth']), dtype=bool)
    maskS = np.zeros((D['VertYNuDepth'], D['HoriXNuDepth']), dtype=bool)

    for w in range(1, len(gs_files) + 1):
        count = 0
        for i in range(batch_row[w - 1], batch_row[w]):
            if i <= RowskyBottom:
                ratio = PatchSkyBottom / RowskyBottom
                top = int(np.ceil((i - 1) * ratio + 1))
                bot = int(np.ceil(i * ratio))
            else:
                ratio = (D['VertYNuDepth'] - PatchSkyBottom) / (NuRow - RowskyBottom)
                top = int(np.ceil((i - RowskyBottom - 1) * ratio + 1)) + PatchSkyBottom
                bot = int(np.ceil((i - RowskyBottom) * ratio)) + PatchSkyBottom

            fea = gen_fea_vector(f, fsup,
                                 np.arange(top, bot + 1),
                                 np.arange(1, D['HoriXNuDepth'] + 1),
                                 near=0)               # 注意：原版此处 near=0
            A = np.vstack([np.ones(fea.shape[1]), fea])
            thG = np.asarray(gs_files[w - 1]['thetaG'][0, count]).ravel()
            thS = np.asarray(gs_files[w - 1]['thetaS'][0, count]).ravel()
            maskG[top - 1:bot, :] = (_sigmoid(thG @ A)
                                     .reshape(bot - top + 1, D['HoriXNuDepth'])
                                     > D['GroundThreshold'])
            maskS[top - 1:bot, :] = (_sigmoid(thS @ A)
                                     .reshape(bot - top + 1, D['HoriXNuDepth'])
                                     > D['SkyThreshold'])
            count += 1
    return maskG, maskS
