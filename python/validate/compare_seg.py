# -*- coding: utf-8 -*-
"""比对 mex segmentImgOpt 与 skimage felzenszwalb 的原始输出。"""
import os
import sys

import numpy as np
from scipy.io import loadmat
from skimage.segmentation import felzenszwalb

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, 'python'))
from make3d import utils                                            # noqa: E402

M = loadmat(os.path.join(ROOT, 'python', 'output', 'mrf_test', 'mat_seg.mat'),
            squeeze_me=False)
a_mat = M['a']
imgr_mat = M['imgr']

img = utils.imread(os.path.join(ROOT, 'python', 'input', 'test1.jpg'))
imgr_py = utils.imresize(img, (904, 1204), 'nearest')
eq = imgr_py == imgr_mat
print('imgr 相同:', np.array_equal(imgr_py, imgr_mat),
      '差异像素:', int((~eq).sum()), '/', eq.size)
if not np.array_equal(imgr_py, imgr_mat):
    d = imgr_py != imgr_mat
    print('imgr dtype: py=%s mat=%s' % (imgr_py.dtype, imgr_mat.dtype))
    for c in range(3):
        dc = d[..., c]
        print('  通道%d 差异点数: %d' % (c, int(dc.sum())))
        ys, xs = np.nonzero(dc)
        for k in range(min(5, ys.size)):
            y, x = ys[k], xs[k]
            print('    (%d,%d): py=%s mat=%s' % (y, x, imgr_py[y, x, c],
                                                 imgr_mat[y, x, c]))

a_py = felzenszwalb(imgr_py, scale=80.0, sigma=0.4, min_size=80).astype(np.int64) + 1
a_py = a_py[2:-2, 2:-2]
print('形状: py=%s mat=%s' % (a_py.shape, a_mat.shape))
print('标签数: py=%d mat=%d' % (len(np.unique(a_py)), len(np.unique(a_mat))))
d = a_py != a_mat
print('差异像素: %d/%d (%.1f%%)' % (d.sum(), d.size, 100.0 * d.sum() / d.size))
if d.any():
    ys, xs = np.nonzero(d)
    for k in range(min(6, ys.size)):
        y, x = ys[k], xs[k]
        print('  (%d,%d) py=%d mat=%d' % (y, x, a_py[y, x], a_mat[y, x]))
