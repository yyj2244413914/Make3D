# -*- coding: utf-8 -*-
"""形状特征逐维对比（用与 MATLAB 一致的标签空间）。"""
import os
import sys

import numpy as np
import scipy.io as sio

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from make3d import utils, features

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    m = sio.loadmat(os.path.join(HERE, 'matlab_pred.mat'), struct_as_record=False)
    sup_m = np.asarray(m['Sup'][0, 0])
    med_m = np.asarray(m['MedSup'])
    fs_m = np.asarray(m['FeatureSup'].todense())      # 13 x (maxlabel+1)
    fs_m = fs_m.T                                     # (maxlabel+1, 13)

    D = dict(utils.DEFAULTS)
    down = utils.imresize_labels(med_m, (55, 305))
    mine_sup, tab = features.premerge(down.copy(), 5)
    P = utils.load_params(utils.find_params_dir())
    fs_p = features.shape_features(D, mine_sup, med_m, tab, P['SFeaMax'])

    # 在标签一致的像素上逐个特征对比（MATLAB 标签 1 索引 → fs_m[label-1]）
    ok = mine_sup == sup_m
    lab = sup_m[ok]
    d = np.abs(fs_m[lab - 1] - fs_p[lab])
    names = ['1面积', '2 x50', '3 y50', '4 x^2', '5 y^2', '6 x10', '7 y10',
             '8 x90', '9 y90', '10邻居', '11 sqrt1', '12 sqrt2', '13 acos']
    print('标签一致像素: %d' % ok.sum())
    for i, n in enumerate(names):
        print('%-8s mean|d| %.3e   max|d| %.3e' % (n, d[:, i].mean(), d[:, i].max()))
    # 取一个具体标签看数值
    lab0 = lab[0]
    print('示例标签', int(lab0))
    print('MATLAB:', fs_m[lab0 - 1])
    print('Python:', fs_p[lab0])


if __name__ == '__main__':
    main()
