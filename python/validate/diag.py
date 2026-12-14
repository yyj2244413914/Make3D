# -*- coding: utf-8 -*-
"""诊断：逐列对比 MATLAB 与 Python 的 TextureFeature.Abs / 超像素，定位差异来源。"""
import os
import sys

import numpy as np
import scipy.io as sio

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from make3d import utils, features

HERE = os.path.dirname(os.path.abspath(__file__))
MAT = os.path.join(HERE, 'matlab_pred.mat')
IMG = r'E:\Make3D\Assets\pic1.png'


def main():
    m = sio.loadmat(MAT, squeeze_me=False, struct_as_record=False)

    # ---- MATLAB 侧 ----
    sup_m = m['Sup']                      # 1x3 cell
    sup1_m = np.asarray(sup_m[0, 0])
    med_m = np.asarray(m['MedSup'])
    abs_m = np.asarray(m['TextureFeature'][0, 0].Abs)
    fs_m = m['FeatureSup']                # 稀疏 13xN

    # ---- Python 侧 ----
    img = utils.imread(IMG)
    D = dict(utils.DEFAULTS)
    med, s1, s2, s3, tab = features.gen_sups(img, D)
    P = utils.load_params(utils.find_params_dir())
    Abs = features.texture_features(D, img, s2, s1, med, P['FeaMax'])

    print('== 超像素 ==')
    print('MedSup 标签数: MATLAB %d  Python %d' %
          (len(np.unique(med_m)), len(np.unique(med))))
    print('Sup1   标签数: MATLAB %d  Python %d' %
          (len(np.unique(sup1_m)), len(np.unique(s1))))
    print('MedSup 尺寸: MATLAB %s  Python %s' % (med_m.shape, med.shape))

    # MedSup 标签直方图对比（排序后的分布）
    hm = np.bincount(med_m.ravel())
    hp = np.bincount(med.ravel())
    n = min(hm.size, hp.size)
    print('MedSup 前 10 大分量占比 MATLAB:', np.sort(hm)[-10:][::-1][:10] / med_m.size)
    print('MedSup 前 10 大分量占比 Python :', np.sort(hp)[-10:][::-1][:10] / med.size)

    print('== 纹理特征逐列相关系数 ==')
    for cols, name in [(range(1, 35), 'scale1(2..34)'), (range(35, 69), 'scale2'),
                       (range(69, 103), 'scale3'), (range(103, 104), 'ground')]:
        c = [np.corrcoef(abs_m[:, j], Abs[:, j])[0, 1] for j in cols]
        print('%-14s mean %.4f  min %.4f  max %.4f' %
              (name, np.nanmean(c), np.nanmin(c), np.nanmax(c)))
    c1 = [np.corrcoef(abs_m[:, j], Abs[:, j])[0, 1] for j in range(1, 35)]
    print('scale1 H2(2..18) mean %.4f | H4(19..34) mean %.4f' %
          (np.nanmean(c1[:17]), np.nanmean(c1[17:])))

    # sup 索引列一致性（对齐后）
    sup_col_m = abs_m[:, 0].astype(np.int64)
    sup_col_p = Abs[:, 0].astype(np.int64)
    agree = np.mean(sup_col_m == sup_col_p)
    print('sup 索引列逐点一致率: %.4f' % agree)


if __name__ == '__main__':
    main()
