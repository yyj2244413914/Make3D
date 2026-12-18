# -*- coding: utf-8 -*-
"""比对 MATLAB imread 与 PIL imread 的解码结果。"""
import os
import sys

import numpy as np
from scipy.io import loadmat

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, 'python'))
from make3d import utils                                            # noqa: E402

M = loadmat(os.path.join(ROOT, 'python', 'output', 'mrf_test', 'mat_img.mat'),
            squeeze_me=False)
img_mat = M['img']
img_py = utils.imread(os.path.join(ROOT, 'python', 'input', 'test1.jpg'))
print('形状: py=%s mat=%s, dtype: py=%s mat=%s'
      % (img_py.shape, img_mat.shape, img_py.dtype, img_mat.dtype))
d = img_py != img_mat
print('差异像素: %d / %d (%.2f%%)' % (d.sum(), d.size, 100.0 * d.sum() / d.size))
for c in range(3):
    dc = d[..., c]
    print('  通道%d: %d 个差异' % (c, int(dc.sum())))
    ys, xs = np.nonzero(dc)
    for k in range(min(8, ys.size)):
        y, x = ys[k], xs[k]
        print('    (%d,%d): py=%s mat=%s' % (y, x, img_py[y, x, c],
                                             img_mat[y, x, c]))
