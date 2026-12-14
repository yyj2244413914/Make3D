# -*- coding: utf-8 -*-
"""Make3D Python 版 —— 单张照片 → 深度图 + 3D 模型（WRL/PLY）。

用法：
    python make3d.py <图片> [-o 输出目录] [--params 参数目录]
    python make3d.py Assets/../pic1.png -o out

输出（默认与图片同目录）：
    <名>_depth.npy   55x305 深度图（米）
    <名>_depth.png   深度可视化（放大到原图尺寸）
    <名>_mesh.wrl    VRML2 3D 模型（可用 watch3D.py 或 3dviewer.net 查看）
    <名>_mesh.jpg    贴图（原图拷贝）
    <名>_mesh.ply    PLY 网格（MeshLab/CloudCompare）
    <名>_sup.png     超像素分割可视化
"""
import argparse
import os
import sys
import time

import numpy as np

from make3d import utils
from make3d.features import gen_sups, texture_features, shape_features
from make3d.predict import predict_depth_var, predict_ground_sky
from make3d.mesh import positions_and_texcoords, build_mesh, write_wrl, write_ply


def _log(msg):
    print(msg, flush=True)


def colorize(depth, out_size):
    """深度图彩色化（turbo 色图，nearest 放大到 out_size=(H,W)）。"""
    import matplotlib
    matplotlib.use('Agg')
    from PIL import Image
    d = np.asarray(depth, dtype=np.float64)
    finite = d[np.isfinite(d)]
    lo, hi = (np.percentile(finite, 2), np.percentile(finite, 98)) if finite.size else (0, 1)
    norm = np.clip((d - lo) / max(hi - lo, 1e-9), 0.0, 1.0)
    rgb = matplotlib.colormaps['turbo'](norm)[..., :3]
    pil = Image.fromarray((rgb * 255).astype(np.uint8))
    pil = pil.resize((out_size[1], out_size[0]), Image.NEAREST)
    return np.asarray(pil)


def sup_visualization(labels):
    """超像素标签彩色可视化。"""
    import matplotlib
    matplotlib.use('Agg')
    from PIL import Image
    labels = np.asarray(labels, dtype=np.int64)
    norm = (labels - labels.min()) / max(labels.max() - labels.min(), 1)
    rgb = matplotlib.colormaps['turbo'](norm)[..., :3]
    return np.asarray(Image.fromarray((rgb * 255).astype(np.uint8)))


def main(argv=None):
    ap = argparse.ArgumentParser(description='Make3D Python：单张照片 → 深度图 + 3D 模型')
    ap.add_argument('image', help='输入图片路径')
    ap.add_argument('-o', '--out', default=None, help='输出目录（默认与图片同目录）')
    ap.add_argument('--params', default=None, help='Parameters 目录（默认自动查找 matlab/Parameters）')
    ap.add_argument('--no-mesh', action='store_true', help='跳过 3D 网格输出')
    ap.add_argument('--no-viz', action='store_true', help='跳过可视化输出')
    args = ap.parse_args(argv)

    t0 = time.time()
    img_path = os.path.abspath(args.image)
    if not os.path.isfile(img_path):
        print('文件不存在:', img_path)
        return 1
    stem = os.path.splitext(os.path.basename(img_path))[0]
    out_dir = os.path.abspath(args.out) if args.out else os.path.dirname(img_path)
    os.makedirs(out_dir, exist_ok=True)

    params_dir = args.params or utils.find_params_dir()
    _log('参数目录: %s' % params_dir)
    P = utils.load_params(params_dir)
    D = dict(utils.DEFAULTS)

    _log('读取图片... %s' % img_path)
    img = utils.imread(img_path)
    _log('  %d x %d, %.1f 秒' % (img.shape[1], img.shape[0], time.time() - t0))

    _log('超像素分割（3 尺度 Felzenszwalb）...')
    med_sup, sup1, sup2, sup3, table = gen_sups(img, D)
    _log('  中分辨率 %dx%d，超像素 %d 个，%.1f 秒'
         % (med_sup.shape[1], med_sup.shape[0], len(np.unique(sup1)), time.time() - t0))

    _log('纹理特征（17 通道滤波器组 x 3 尺度 x H2/H4）...')
    Abs = texture_features(D, img, sup2, sup1, med_sup, P['FeaMax'], normalize=True)
    _log('  特征矩阵 %d x %d，%.1f 秒' % (Abs.shape[0], Abs.shape[1], time.time() - t0))

    _log('形状特征（13 维）...')
    fsup = shape_features(D, sup1, med_sup, table, P['SFeaMax'])

    _log('地面/天空分类...')
    mask_g, mask_sky = predict_ground_sky(D, Abs, fsup, P['gs'])
    # CleanedSupNew：官方默认 SkyThreshold=1 → maskSky 恒为 False，天空清理为空操作，
    # 因此 SupOri 直接取 Sup1（与原版实际行为一致）。
    sup_ori = sup1.copy()
    _log('  地面点 %d / %d' % (int(mask_g.sum()), mask_g.size))

    _log('深度/方差回归...')
    with np.errstate(over='ignore', invalid='ignore'):
        depth, var = predict_depth_var(D, Abs, fsup, P['thiRow'], P['VarRow'])

    # 官方 ReportPlaneParaMRF_Conditioned.m: ClosestDist=1, FarestDist=1.5*median(depthMap)
    # 无 MRF 版本沿用同一裁剪（天空/离群点被压到最远距离）。
    finite_d = depth[np.isfinite(depth)]
    closest, farest = 1.0, 1.5 * float(np.median(finite_d)) if finite_d.size else 250.0
    depth_c = np.clip(np.nan_to_num(depth, nan=farest, posinf=farest, neginf=closest),
                      closest, farest)

    np.save(os.path.join(out_dir, stem + '_depth.npy'), depth)
    _log('  深度 [%.2f, %.2f] 米 → 裁剪到 [%.1f, %.1f]（官方同款）'
         % (float(np.min(finite_d)) if finite_d.size else 0,
            float(np.max(finite_d)) if finite_d.size else 0, closest, farest))

    if not args.no_mesh:
        _log('生成 3D 网格...')
        pos, tex = positions_and_texcoords(D, depth_c)
        verts, uvs, tris = build_mesh(pos, tex, sup_ori)
        wrl_path = os.path.join(out_dir, stem + '_mesh.wrl')
        write_wrl(wrl_path, stem + '_mesh', verts, uvs, tris)
        write_ply(os.path.join(out_dir, stem + '_mesh.ply'), verts, tris)
        from PIL import Image
        Image.fromarray(img).save(os.path.join(out_dir, stem + '_mesh.jpg'), quality=95)
        _log('  顶点 %d，三角面 %d' % (verts.shape[0], tris.shape[0]))
        _log('  已写出 %s（可用 watch3D.py 查看）' % wrl_path)

    if not args.no_viz:
        _log('深度可视化...')
        from PIL import Image
        Image.fromarray(colorize(depth_c, img.shape[:2])).save(
            os.path.join(out_dir, stem + '_depth.png'))
        Image.fromarray(sup_visualization(med_sup)).save(
            os.path.join(out_dir, stem + '_sup.png'))

    _log('完成。总耗时 %.1f 秒' % (time.time() - t0))
    return 0


if __name__ == '__main__':
    sys.exit(main())
