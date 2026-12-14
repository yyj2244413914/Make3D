# -*- coding: utf-8 -*-
"""逐行对比组装后的特征向量 FeaVector（MATLAB vs Python）。"""
import os
import sys

import numpy as np
import scipy.io as sio

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from make3d import utils, features

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    m = sio.loadmat(os.path.join(HERE, 'matlab_pred.mat'), struct_as_record=False)
    abs_m = np.asarray(m['TextureFeature'][0, 0].Abs)
    fsup_m = np.asarray(m['FeatureSup'].todense()).T      # (maxlabel+1, 13)

    fea_m = features.gen_fea_vector(abs_m, fsup_m, np.arange(1, 56), np.arange(1, 306), near=1)

    img = utils.imread(r'E:\Make3D\Assets\pic1.png')
    D = dict(utils.DEFAULTS)
    med, s1, s2, s3, tab = features.gen_sups(img, D)
    P = utils.load_params(utils.find_params_dir())
    Abs = features.texture_features(D, img, s2, s1, med, P['FeaMax'])
    fsup_p = features.shape_features(D, s1, med, tab, P['SFeaMax'])
    fea_p = features.gen_fea_vector(Abs, fsup_p, np.arange(1, 56), np.arange(1, 306), near=1)

    print('fea_m', fea_m.shape, 'fea_p', fea_p.shape)
    c = np.array([np.corrcoef(fea_m[i], fea_p[i])[0, 1] for i in range(fea_m.shape[0])])
    sections = [('fsup 1..13', range(0, 13)), ('tex hi 14..183', range(13, 183)),
                ('tex med 184..353', range(183, 353)),
                ('tex low 354..523', range(353, 523)), ('other 524', range(523, 524))]
    for name, rng in sections:
        seg = c[rng]
        print('%-16s mean %.5f  min %.5f' % (name, seg.mean(), seg.min()))
    bad = np.nonzero(c < 0.9)[0]
    print('低相关行数:', bad.size, '前10:', bad[:10])
    # 用 MATLAB 权重回放深度
    P2 = utils.load_params(utils.find_params_dir())
    thi = np.asarray(P2['thiRow'])
    N = 16775
    Am = np.vstack([np.ones(N), fea_m])
    Ap = np.vstack([np.ones(N), fea_p])
    dm = np.zeros(N); dp = np.zeros(N)
    for r in range(55):
        idx = np.arange(r, N, 55)
        dm[idx] = np.exp(Am[:, idx].T @ thi[:, r])
        dp[idx] = np.exp(Ap[:, idx].T @ thi[:, r])
    ok = np.isfinite(dm) & np.isfinite(dp)
    print('深度 corr: %.6f' % np.corrcoef(dm[ok], dp[ok])[0, 1])
    print('深度 median rel err: %.4f' % np.median(np.abs(dm[ok] - dp[ok]) / dm[ok]))


if __name__ == '__main__':
    main()
