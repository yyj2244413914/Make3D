# -*- coding: utf-8 -*-
"""比对 MATLAB imresize nearest 索引映射。"""
import os
import numpy as np
from scipy.io import loadmat

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
M = loadmat(os.path.join(ROOT, 'python', 'output', 'mrf_test', 'mat_map.mat'),
            squeeze_me=False)
y = M['y'].ravel()          # 1 基输入索引
y2 = M['y2'].ravel()

for name, mat_idx, H, Ho in [('y(1706->904)', y, 1706, 904),
                             ('y2(1280->1204)', y2, 1280, 1204)]:
    py = np.minimum(np.floor((np.arange(Ho) + 0.5) * H / Ho).astype(np.int64),
                    H - 1) + 1
    d = py != mat_idx
    print('%s: 差异 %d/%d' % (name, int(d.sum()), Ho))
    bad = np.nonzero(d)[0]
    for k in bad[:10]:
        print('  k=%d: py=%d mat=%d  (k+0.5)*H/Ho=%.6f'
              % (k, py[k], mat_idx[k], (k + 0.5) * H / Ho))
    if bad.size:
        k = bad[-1]
        print('  ...最后 k=%d: py=%d mat=%d' % (k, py[k], mat_idx[k]))
