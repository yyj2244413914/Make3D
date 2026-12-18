# -*- coding: utf-8 -*-
"""聚焦比对：超像素/邻接表/TextSup/多尺度表 与 MATLAB dump。"""
import os
import sys

import numpy as np
from scipy.io import loadmat

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, 'python'))
from make3d import utils                                            # noqa: E402
from make3d.features import gen_sups, clean_sup_sky, shape_features  # noqa: E402
from make3d.predict import predict_ground_sky                       # noqa: E402
from make3d.multiscale import multiscale_analyze                    # noqa: E402

SCRATCH = os.path.join(ROOT, 'matlab', 'Codes', 'LearningCode', 'scratch')


def main():
    B = loadmat(os.path.join(SCRATCH, 'test1_BInf.mat'), squeeze_me=False)
    I = loadmat(os.path.join(SCRATCH, 'test1_IM.mat'), squeeze_me=False)
    A = loadmat(os.path.join(SCRATCH, 'test1_mrf_AInfnew.mat'), squeeze_me=False)

    P = utils.load_params(utils.find_params_dir())
    D = dict(utils.DEFAULTS)
    img = utils.imread(os.path.join(ROOT, 'python', 'input', 'test1.jpg'))

    med_sup, sup1, sup2, sup3, table = gen_sups(img, D)
    supM = [B['Sup'][0, k] for k in range(3)]

    for name, py, m in [('MedSup', med_sup, B['MedSup']),
                        ('Sup1', sup1, supM[0]),
                        ('Sup2', sup2, supM[1]),
                        ('Sup3', sup3, supM[2])]:
        eq = np.array_equal(np.asarray(py), np.asarray(m))
        print('%s: 相同=%s, py标签数=%d, mat标签数=%d' % (
            name, eq, len(np.unique(py)), len(np.unique(m))))
        if not eq:
            d = np.asarray(py) != np.asarray(m)
            print('   差异点数=%d/%d' % (d.sum(), d.size))
            ys, xs = np.nonzero(d)
            for k in range(min(5, ys.size)):
                y, x = ys[k], xs[k]
                print('   (%d,%d): py=%s mat=%s' % (y, x, py[y, x], m[y, x]))

    # 邻接表（premerge 后）
    tM = B['SupNeighborTable']
    print('SupNeighborTable: 相同=%s, py nnz=%d, mat nnz=%d, py尺寸=%s mat尺寸=%s'
          % (np.array_equal(table, tM), np.count_nonzero(table),
             np.count_nonzero(tM), table.shape, tM.shape))

    # 清洗后的 Sup / SupOri / 邻接表
    sup_c, sup_ori, table_c = clean_sup_sky(D, sup1, np.zeros((55, 305), bool),
                                            table)
    print('Sup清洗后: 相同=%s 标签数=%d' % (np.array_equal(sup_c, supM[0]),
                                          len(np.unique(sup_c))))
    print('SupOri: 相同=%s' % np.array_equal(sup_ori, B['SupOri']))
    print('NeighborTable清洗后: 相同=%s nnz=%d/%d'
          % (np.array_equal(table_c, A['SupNeighborTable']),
             np.count_nonzero(table_c), np.count_nonzero(A['SupNeighborTable'])))


if __name__ == '__main__':
    main()
