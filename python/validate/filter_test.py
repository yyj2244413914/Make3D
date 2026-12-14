# -*- coding: utf-8 -*-
"""对比 MATLAB calculateFilterBanks_old 与 Python filter_banks。"""
import os
import sys

import numpy as np
import scipy.io as sio

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from make3d import filters

m = sio.loadmat(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              'filter_ref.mat'))
H_m = np.asarray(m['H'], dtype=np.float64)
img = np.asarray(m['img'], dtype=np.uint8)
H_p = filters.filter_banks(img)

print('shape:', H_m.shape, H_p.shape)
for c in range(17):
    d = H_m[..., c] - H_p[..., c]
    print('ch %2d  max|diff| %.4e  corr %.6f' % (c, np.abs(d).max(),
                                                 np.corrcoef(H_m[..., c].ravel(),
                                                             H_p[..., c].ravel())[0, 1]))
