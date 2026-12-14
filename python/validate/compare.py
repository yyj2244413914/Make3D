# -*- coding: utf-8 -*-
"""对比 MATLAB 与 Python 的 Predicted.depthMap（验证移植正确性）。

用法（先跑完 matlab_depth.m 与 make3d.py）：
    python validate/compare.py
"""
import os
import sys

import numpy as np
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))
MAT = os.path.join(HERE, 'matlab_pred.mat')
PY = os.path.join(HERE, '..', 'output', 'pic1_depth.npy')


def main():
    if not os.path.isfile(MAT):
        print('缺少 %s —— 先运行 matlab -batch "run(validate/matlab_depth.m)"' % MAT)
        return 1
    if not os.path.isfile(PY):
        print('缺少 %s —— 先运行 python make3d.py' % PY)
        return 1

    m = sio.loadmat(MAT, squeeze_me=False, struct_as_record=False)
    pred = m['Predicted'][0, 0]
    mdepth = np.asarray(pred.depthMap.todense(), dtype=np.float64) \
        if hasattr(pred.depthMap, 'todense') else np.asarray(pred.depthMap, dtype=np.float64)
    mvar = np.asarray(pred.VarMap.todense(), dtype=np.float64) \
        if hasattr(pred.VarMap, 'todense') else np.asarray(pred.VarMap, dtype=np.float64)
    pdepth = np.load(PY).astype(np.float64)

    if mdepth.shape != pdepth.shape:
        print('形状不一致: MATLAB %s vs Python %s' % (mdepth.shape, pdepth.shape))
        return 1

    # 只比较两侧都有限的值
    ok = np.isfinite(mdepth) & np.isfinite(pdepth)
    print('有限点: %d / %d' % (int(ok.sum()), ok.size))
    md = mdepth[ok]
    pd = pdepth[ok]

    abs_err = np.abs(md - pd)
    rel_err = abs_err / np.maximum(np.abs(md), 1e-6)
    print('深度: MATLAB 范围 [%.3f %.3f]  Python 范围 [%.3f %.3f]'
          % (md.min(), md.max(), pd.min(), pd.max()))
    print('相关系数  corr = %.6f' % np.corrcoef(md, pd)[0, 1])
    print('绝对误差  mean %.3f  median %.3f  p90 %.3f' %
          (abs_err.mean(), np.median(abs_err), np.percentile(abs_err, 90)))
    print('相对误差  mean %.3f%%  median %.3f%%  p90 %.3f%%' %
          (rel_err.mean() * 100, np.median(rel_err) * 100,
           np.percentile(rel_err, 90) * 100))

    corr = np.corrcoef(md, pd)[0, 1]
    if corr > 0.95 and np.median(rel_err) < 0.10:
        print('结论: 高度一致（移植可信）')
        return 0
    elif corr > 0.85 and np.median(rel_err) < 0.25:
        print('结论: 大体一致（可能存在分割/插值的细微差异）')
        return 0
    else:
        print('结论: 差异较大，需要排查（多半是超像素分割实现差异）')
        return 2


if __name__ == '__main__':
    sys.exit(main())
