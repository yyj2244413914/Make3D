# -*- coding: utf-8 -*-
"""用 MATLAB 的标签/Abs 组装特征向量，只替换形状特征，验证 shape_features 数值正确性。"""
import os
import sys

import numpy as np
import scipy.io as sio

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from make3d import utils, features

HERE = os.path.dirname(os.path.abspath(__file__))


def build_table(sup):
    H, W = sup.shape
    table = np.zeros((int(sup.max()) + 1, int(sup.max()) + 1), dtype=np.int64)
    imf = sup.ravel(order='F')
    for p in range((W - 1) * H):
        a, b = int(imf[p]), int(imf[p + H])
        table[a, b] = 1
        table[b, a] = 1
        if p % H != H - 1:
            c = int(imf[p + 1])
            table[a, c] = 1
            table[c, a] = 1
    return table


def main():
    m = sio.loadmat(os.path.join(HERE, 'matlab_pred.mat'), struct_as_record=False)
    abs_m = np.asarray(m['TextureFeature'][0, 0].Abs)
    fsup_m = np.asarray(m['FeatureSup'].todense()).T
    sup_m = np.asarray(m['Sup'][0, 0])
    med_m = np.asarray(m['MedSup'])
    P = utils.load_params(utils.find_params_dir())

    # 我的形状特征（用 MATLAB 的标签空间计算）
    tab = build_table(sup_m)
    fsup_p = features.shape_features(dict(utils.DEFAULTS), sup_m, med_m, tab, P['SFeaMax'])

    # 用 MATLAB 的 Abs（含 MATLAB 标签）组装两个特征向量
    fea_m = features.gen_fea_vector(abs_m, fsup_m, np.arange(1, 56), np.arange(1, 306), near=1)
    fea_p = features.gen_fea_vector(abs_m, fsup_p, np.arange(1, 56), np.arange(1, 306), near=1)

    c = np.array([np.corrcoef(fea_m[i], fea_p[i])[0, 1] for i in range(13)])
    print('fsup 各行 corr:', np.round(c, 6))
    d = np.abs(fea_m[:13] - fea_p[:13])
    print('fsup 逐行 mean|d|:', np.round(d.mean(axis=1), 6))

    # 深度回放
    thi = P['thiRow']
    N = 16775
    Am = np.vstack([np.ones(N), fea_m])
    Ap = np.vstack([np.ones(N), fea_p])
    dm = np.zeros(N)
    dp = np.zeros(N)
    for r in range(55):
        idx = np.arange(r, N, 55)
        dm[idx] = np.exp(Am[:, idx].T @ thi[:, r])
        dp[idx] = np.exp(Ap[:, idx].T @ thi[:, r])
    ok = np.isfinite(dm) & np.isfinite(dp)
    print('深度 corr: %.6f' % np.corrcoef(dm[ok], dp[ok])[0, 1])
    print('深度 median rel err: %.6f' % np.median(np.abs(dm[ok] - dp[ok]) / dm[ok]))


if __name__ == '__main__':
    main()
