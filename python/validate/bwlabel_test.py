# -*- coding: utf-8 -*-
"""对照 bwlabel_ref.txt 验证 scipy.ndimage.label 的编号是否与 MATLAB bwlabel(4) 一致。"""
import numpy as np
from scipy import ndimage

m = np.array([
    [1, 1, 0, 1, 0],
    [0, 1, 0, 1, 1],
    [1, 0, 0, 0, 1],
    [1, 1, 0, 1, 0],
    [0, 0, 1, 1, 1],
])
struct = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], dtype=bool)
L, num = ndimage.label(m, structure=struct)
print('num =', num)
print(L)
