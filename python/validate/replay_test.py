# -*- coding: utf-8 -*-
"""用 MATLAB 自己的 Abs+fsup 回放深度，验证回归接线；再与保存的 Predicted.depthMap 对比。"""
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
    fsup_m_raw = np.asarray(m['FeatureSup'].todense()).T        # (604, 13)，行0=标签1
    fsup_m = np.vstack([np.zeros((1, 13)), fsup_m_raw])          # 标签直接索引
    mdepth = np.asarray(m['Predicted'][0, 0].depthMap.todense())
    P = utils.load_params(utils.find_params_dir())
    thi = np.asarray(P['thiRow'])

    fea = features.gen_fea_vector(abs_m, fsup_m, np.arange(1, 56), np.arange(1, 306), near=0)
    N = 16775
    A = np.vstack([np.ones(N), fea])
    dp = np.zeros(N)
    for r in range(55):
        idx = np.arange(r, N, 55)
        dp[idx] = np.exp(A[:, idx].T @ thi[:, r])
    dp = dp.reshape(55, 305, order='F')
    ok = np.isfinite(mdepth) & np.isfinite(dp)
    print('回放 vs MATLAB saved depthMap:')
    print('  corr: %.6f' % np.corrcoef(mdepth[ok], dp[ok])[0, 1])
    print('  max|rel|: %.4f' % np.max(np.abs(mdepth[ok] - dp[ok]) / mdepth[ok]))
    print('  mean|rel|: %.4f' % np.mean(np.abs(mdepth[ok] - dp[ok]) / mdepth[ok]))


if __name__ == '__main__':
    main()
