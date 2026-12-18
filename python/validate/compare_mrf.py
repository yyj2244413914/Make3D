# -*- coding: utf-8 -*-
"""MRF 全流程 Python ↔ MATLAB 逐阶段比对。

先运行 MATLAB：
  "D:\MatLab\bin\matlab.exe" -batch "run('E:\一些论文\Make3D\python\validate\mrf_dump.m')"
再运行本脚本：
  cd E:\一些论文\Make3D\python
  python validate\compare_mrf.py
"""
import os
import sys
import time

import numpy as np
from scipy.io import loadmat

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from make3d import utils                      # noqa: E402
from make3d.features import (gen_sups, texture_features, shape_features,  # noqa: E402
                             clean_sup_sky)
from make3d.predict import predict_depth_var, predict_ground_sky         # noqa: E402
from make3d.mrf import run_complete_mrf                                   # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRATCH = os.path.join(ROOT, 'matlab', 'Codes', 'LearningCode', 'scratch')
IMG = os.path.join(ROOT, 'python', 'input', 'test1.jpg')


def load(name):
    path = os.path.join(SCRATCH, name)
    print('加载 %s' % path)
    return loadmat(path, squeeze_me=False)


def rpt(name, a, b, tol_rel=1e-4, tol_abs=None):
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.shape != b.shape:
        print('  [FAIL] %s 形状不一致: %s vs %s' % (name, a.shape, b.shape))
        return False
    if not np.isfinite(a).any() or not np.isfinite(b).any():
        print('  [WARN] %s 存在非有限值' % name)
    with np.errstate(invalid='ignore', divide='ignore'):
        diff = np.abs(a - b)
        denom = np.maximum(np.abs(b), 1.0)
        rel = diff / denom
        bad = np.isfinite(rel) & (rel > tol_rel)
    if tol_abs is not None:
        bad = bad & (diff > tol_abs)
    max_rel = np.nanmax(rel) if rel.size else 0.0
    print('  [%s] %s: max相对误差=%.3e, 超出阈值点数=%d/%d'
          % ('OK' if not bad.any() else 'FAIL', name, max_rel, int(bad.sum()),
             a.size))
    if bad.any():
        idx = np.argwhere(bad)
        print('     最差位置:', idx[:5].tolist(), '值: py=', a[tuple(idx[0])],
              ' mat=', b[tuple(idx[0])])
    return not bad.any()


def main():
    B = load('test1_BInf.mat')
    I = load('test1_IM.mat')
    A = load('test1_AInfnew.mat')

    # ---- MATLAB 侧 ----
    supM = [B['Sup'][0, k] for k in range(3)]
    sup_oriM = B['SupOri']
    medM = B['MedSup']
    predM = B['Predicted'][0, 0]
    depthM = predM['depthMap']
    maskgM = B['maskg']
    maskSkyM = B['maskSky']
    textSupM = I['TextSup']
    featSupM = I['FeatureSup']
    texFeaM = I['TextureFeature'][0, 0]['Abs']
    fitM = A['FitDepth']
    rayM = A['Ray']
    rayOriM = A['RayOri']
    tableM = A['SupNeighborTable']
    msTableM = A['MultiScaleSupTable']

    # ---- Python 侧 ----
    P = utils.load_params(utils.find_params_dir())
    D = dict(utils.DEFAULTS)
    img = utils.imread(IMG)

    t0 = time.time()
    med_sup, sup1, sup2, sup3, table = gen_sups(img, D)
    print('gen_sups %.1fs' % (time.time() - t0))
    rpt('MedSup', med_sup, medM, tol_rel=0)
    rpt('Sup2', sup2, supM[1], tol_rel=0)
    rpt('Sup3', sup3, supM[2], tol_rel=0)

    Abs, text_sup = texture_features(D, img, sup2, sup1, med_sup,
                                     P['FeaMax'], normalize=True)
    rpt('TextureFeature.Abs', Abs, texFeaM, tol_rel=1e-5)
    for m in range(6):
        for j in range(2):
            rpt('TextSup{%d,%d}' % (m + 1, j + 1), text_sup[m][j],
                textSupM[m, j], tol_rel=0)

    fsup = shape_features(D, sup1, med_sup, table, P['SFeaMax'])
    # Python fsup: (max_label+1,13)（行 0 = 标签 0 恒零）→ 转置后去掉列 0
    rpt('FeatureSup', fsup.T[:, 1:], featSupM, tol_rel=1e-6)

    mask_g, mask_sky = predict_ground_sky(D, Abs, fsup, P['gs'])
    rpt('maskg', mask_g, maskgM.astype(bool), tol_rel=0)
    rpt('maskSky', mask_sky, maskSkyM.astype(bool), tol_rel=0)

    sup_c, sup_ori, table_c = clean_sup_sky(D, sup1, mask_sky, table)
    sup_afterM = B['Sup'][0, 0]          # _BInf 中的 Sup{1}（清洗后）
    rpt('Sup(清洗后)', sup_c, sup_afterM, tol_rel=0)
    rpt('SupOri', sup_ori, B['SupOri'], tol_rel=0)
    rpt('SupNeighborTable(清洗后)', table_c, A['SupNeighborTable'], tol_rel=0)

    with np.errstate(over='ignore', invalid='ignore'):
        depth, var = predict_depth_var(D, Abs, fsup, P['thiRow'], P['VarRow'])
    rpt('Predicted.depthMap', depth, A['depthMap'], tol_rel=1e-4)

    k = Abs[:, 0].astype(np.int64)
    sup_size = fsup[(k + 12) // 13, (k - 1) % 13].reshape(55, 305, order='F')

    t0 = time.time()
    fit_depth, ray, ray_ori = run_complete_mrf(
        D, img, depth, med_sup, sup_c, sup_ori, text_sup, sup2, table_c,
        sup_size)
    print('run_complete_mrf %.1fs' % (time.time() - t0))

    rpt('RayOri', ray_ori, rayOriM, tol_rel=1e-10)
    rpt('Ray', ray, rayM, tol_rel=1e-10)
    rpt('FitDepth', fit_depth, fitM, tol_rel=1e-3)

    print('DONE')


if __name__ == '__main__':
    main()
