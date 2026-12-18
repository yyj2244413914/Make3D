# -*- coding: utf-8 -*-
"""比对 MATLAB dbg_step*.mat 与 Python dbg_py_step*.npz 的 A/b/S/inq 及中间量。"""
import os
import sys

import numpy as np
from scipy.io import loadmat

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRATCH = os.path.join(ROOT, 'matlab', 'Codes', 'LearningCode', 'scratch')
DBG = os.path.join(ROOT, 'python', 'output', 'mrf_test')


def cmp(name, a, b, tol=1e-8):
    a = np.asarray(a)
    b = np.asarray(b)
    if a.shape != b.shape:
        print('[SHAPE] %s: py=%s mat=%s' % (name, a.shape, b.shape))
        return
    if a.size == 0:
        print('[EMPTY] %s ok' % name)
        return
    d = np.abs(a.astype(np.float64) - b.astype(np.float64))
    denom = np.maximum(np.abs(b.astype(np.float64)), 1e-12)
    bad = d > tol * np.maximum(denom, 1.0)
    print('[%s] %s: maxabs=%.3e, 差异点=%d/%d'
          % ('OK' if not bad.any() else 'DIFF', name, d.max(), int(bad.sum()), a.size))
    if bad.any():
        idx = np.argwhere(bad)
        for i in idx[:4]:
            print('   pos %s: py=%r mat=%r' % (tuple(i), a[tuple(i)], b[tuple(i)]))


def main():
    for step in ('step1', 'step2'):
        mf = os.path.join(SCRATCH, 'dbg_%s_A.mat' % step)
        pf = os.path.join(DBG, 'dbg_py_%s.npz' % step)
        if not os.path.isfile(mf) or not os.path.isfile(pf):
            print('缺少文件: %s / %s' % (mf, pf))
            continue
        M = loadmat(mf, squeeze_me=False)
        P = np.load(pf)
        print('==== %s ====' % step)
        for key in ('A', 'b', 'S', 'inq', 'NewPosiM', 'NewCoPM', 'NewHoriStickM',
                    'NewVertStickM', 'NewRayAllM', 'NewCoPMBound',
                    'NewHoriStickMBound', 'NewVertStickMBound',
                    'NewCoPEstDepth', 'NewEstDepHoriStick',
                    'NewEstDepVertStick', 'NewWeightHoriNeighborStitch',
                    'NewWeightVertNeighborStitch', 'WeightsSelfTerm'):
            if key not in M or key not in P:
                print('[MISSING] %s' % key)
                continue
            m = M[key]
            p = P[key]
            if m.dtype == object:           # cell → 取第一个
                m = m[0, 0]
            if hasattr(m, 'toarray'):
                m = m.toarray()
            cmp(key, p, m)


if __name__ == '__main__':
    main()
