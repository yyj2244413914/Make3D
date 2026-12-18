# -*- coding: utf-8 -*-
"""Make3D 多图 3D 重建（Python）—— 对齐 Windows 移植版 MATLAB image3dstiching 管线。

完整流程（每步对应官方 image3dstiching 源码）：
    1. 单图完整 MRF 推理（OneShot3dEfficient + ReportPlaneParaMRF）
    2. 图像对匹配与几何估计：
       - 对称 SIFT Lowe 比值互匹配（↔ surf/symmatchRConS_thre）
       - 鲁棒 F（USAC_MAGSAC/RANSAC + rank-2 soft-L1 Sampson 精化）→ E → 4 位姿判别
       - 稀疏两视图 LM Bundle Adjustment（支持横竖屏混合 K1/K2，↔ SparseBAWraper）
       - 深度引导极线约束 & NCC 局部稠密匹配（↔ CalMatchSearchRegin / DenseMatch）
       - 精确 1D 加权 L1 中位数尺度拟合（↔ UniformDepthScale）与地面高度（↔ CalGroundLevel）
       - 屏幕空间加速 Möller-Trumbore 遮挡检测 + 遮挡区 NCC 补全（↔ FindOccluPair + CorrolationMatch）
    3. 结合多视角三角化深度（PosiTriM + logistic 权重）对所有连通视图执行第 2 轮 MRF 再推理
       （↔ PlaneParaMRFTriangulateOneShot）
    4. 世界坐标系位姿链式复合（NegI 约定严格对齐 PairReInferenceSepRender.m）
    5. 导出：每视角 *_mesh.wrl / *_mesh.ply / *_mesh.jpg / *_depth.npy / *_depth.png，
             顶层 scene.wrl（VRML2 元模型，兼容 watch3D.py）与合并彩色网格/点云 combined.ply。

用法：
    python multi3d.py <图片文件夹或图片列表...> [-o 输出目录] [--params 参数目录] [--pairs a:b,b:c]
    python multi3d.py input/test1.jpg input/test2.jpg input/test3.jpg -o output/multi_py
"""
import argparse
import json
import os
import sys
import time
from collections import deque

import numpy as np

from make3d import utils
from make3d.mesh import build_mesh, write_wrl, write_ply
from make3d.mrf import run_complete_mrf
from make3d.multiview import (
    infer_single_view,
    detect_sift_features,
    reconstruct_pair,
    pixel_to_grid_rc,
)

IMAGE_EXTS = ('.jpg', '.jpeg', '.png', '.bmp', '.JPG', '.JPEG', '.PNG', '.BMP')


def _log(msg):
    print(msg, flush=True)


def _resolve_inputs(inputs):
    if not inputs:
        inputs = [os.path.join(os.path.dirname(os.path.abspath(__file__)), 'input')]
    paths = []
    for item in inputs:
        p = os.path.abspath(item)
        if os.path.isdir(p):
            for f in sorted(os.listdir(p)):
                if f.endswith(IMAGE_EXTS):
                    paths.append(os.path.join(p, f))
        elif os.path.isfile(p):
            paths.append(p)
        else:
            raise FileNotFoundError('输入不存在: %s' % item)
    # 保序去重
    seen = set()
    uniq = []
    for p in paths:
        norm = os.path.normcase(p)
        if norm not in seen:
            seen.add(norm)
            uniq.append(p)
    return uniq


def _colorize_depth(depth, out_size):
    import matplotlib
    matplotlib.use('Agg')
    from PIL import Image
    d = np.asarray(depth, dtype=np.float64)
    finite = d[np.isfinite(d)]
    lo, hi = (np.percentile(finite, 2), np.percentile(finite, 98)) if finite.size else (0.0, 1.0)
    norm = np.clip((d - lo) / max(hi - lo, 1e-9), 0.0, 1.0)
    rgb = matplotlib.colormaps['turbo'](norm)[..., :3]
    pil = Image.fromarray((rgb * 255).astype(np.uint8))
    return np.asarray(pil.resize((out_size[1], out_size[0]), Image.NEAREST))


def _write_combined_ply(ply_path, all_verts, all_cols, all_tris=None):
    with open(ply_path, 'w', encoding='utf-8') as fp:
        fp.write('ply\nformat ascii 1.0\n')
        fp.write('element vertex %d\n' % all_verts.shape[0])
        fp.write('property float x\nproperty float y\nproperty float z\n')
        fp.write('property uchar red\nproperty uchar green\nproperty uchar blue\n')
        if all_tris is not None and len(all_tris) > 0:
            fp.write('element face %d\n' % all_tris.shape[0])
            fp.write('property list uchar int vertex_indices\n')
        fp.write('end_header\n')
        for v, c in zip(all_verts, all_cols):
            fp.write('%.6f %.6f %.6f %d %d %d\n'
                     % (v[0], v[1], v[2], int(c[0]), int(c[1]), int(c[2])))
        if all_tris is not None and len(all_tris) > 0:
            for t in all_tris:
                fp.write('3 %d %d %d\n' % (t[0], t[1], t[2]))


def _rodrigues_axis_angle(R):
    import cv2
    rv, _ = cv2.Rodrigues(np.asarray(R, dtype=np.float64))
    rv = rv.ravel()
    ang = float(np.linalg.norm(rv))
    if ang < 1e-9:
        return np.array([0.0, 0.0, 1.0]), 0.0
    return rv / ang, ang


def _parse_pairs_arg(pairs_str, stems):
    """解析 --pairs a:b,b:c（支持文件名或无扩展名 stem）→ [(idx1, idx2), ...]。"""
    name_to_idx = {}
    for idx, s in enumerate(stems):
        name_to_idx[s] = idx
        name_to_idx[s.lower()] = idx
    out = []
    for tok in pairs_str.split(','):
        tok = tok.strip()
        if not tok:
            continue
        if ':' in tok:
            a, b = tok.split(':', 1)
        elif '-' in tok:
            a, b = tok.split('-', 1)
        else:
            raise ValueError('无法解析图像对 "%s"，请使用 name1:name2 格式' % tok)
        sa = os.path.splitext(a.strip())[0]
        sb = os.path.splitext(b.strip())[0]
        if sa not in name_to_idx or sb not in name_to_idx:
            raise ValueError('图像对中的名称不在输入列表里: %s, %s' % (sa, sb))
        i, j = name_to_idx[sa], name_to_idx[sb]
        if i != j:
            out.append((i, j))
    return out


def _compose_relative_pose(R_i, T_i, scale_i, pair_res, forward=True):
    """与 PairReInferenceSepRender.m 严格等价的位姿与尺度复合公式：

    已知 X_cam_b = R_ab @ X_cam_a + t_ab 且 local_a * s_a ≈ X_cam_a, local_b * s_b ≈ X_cam_b：
        scale_b = (s_b / s_a) * scale_a
        R_b = R_a @ R_ab^T
        T_b = T_a + R_a @ (-R_ab^T @ (t_ab / s_a * scale_a))
    """
    R_ab = pair_res['R']
    t_ab = pair_res['t']
    s_a, s_b = pair_res['s1'], pair_res['s2']
    if not forward:
        # 逆向 b -> a: R_ba = R_ab^T, t_ba = -R_ab^T @ t_ab
        R_ab = R_ab.T
        t_ab = -R_ab @ t_ab
        s_a, s_b = s_b, s_a

    scale_j = (s_b / max(s_a, 1e-6)) * scale_i
    R_j = R_i @ R_ab.T
    T_j = T_i + R_i @ (-R_ab.T @ (t_ab / max(s_a, 1e-6) * scale_i))
    return R_j, T_j, float(scale_j)


def _select_pairs_auto(views, feats, min_inliers=18):
    """当未指定 --pairs 时，按顺序邻接优先 + 全对候选自动建立最佳连通生成树。"""
    n = len(views)
    # 先测试所有相邻对，若顺序邻接已全连通且质量良好可避免不必要的全局 O(n^2) 计算
    candidates = []
    tested = set()
    seq_edges = [(i, i + 1) for i in range(n - 1)]
    for i, j in seq_edges:
        tested.add((i, j))
        _log('  探测邻接 %s <-> %s:' % (views[i]['stem'], views[j]['stem']))
        res = reconstruct_pair(views[i], views[j], feats[i], feats[j],
                               min_inliers=min_inliers, log_fn=_log)
        if res is not None:
            candidates.append((i, j, res))

    # 检查 0..n-1 是否全部连通；若未全部连通且图像数 <= 12，补充测试其余图像对以防目录排序未按视角顺序
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
            return True
        return False

    for i, j, _ in candidates:
        union(i, j)

    if len(set(find(k) for k in range(n))) > 1 and n <= 12:
        for i in range(n):
            for j in range(i + 1, n):
                if (i, j) in tested:
                    continue
                res = reconstruct_pair(views[i], views[j], feats[i], feats[j],
                                       min_inliers=min_inliers)
                if res is not None:
                    candidates.append((i, j, res))
    return candidates


def main(argv=None):
    ap = argparse.ArgumentParser(
        description='Make3D 多图 3D 重建（Windows MATLAB image3dstiching 完整 Python 复现）')
    ap.add_argument('inputs', nargs='*',
                    help='输入图片文件夹或图片路径列表（默认 python/input）')
    ap.add_argument('-o', '--out', default=None,
                    help='输出目录（默认 输入目录/multi_output）')
    ap.add_argument('--params', default=None,
                    help='Parameters 目录（默认自动查找 matlab/Parameters）')
    ap.add_argument('--pairs', default=None,
                    help='显式指定配对，例如 "test1:test2,test2:test3"（默认自动检测连通生成树）')
    ap.add_argument('--min-inliers', type=int, default=18,
                    help='最小几何内点数阈值（默认 18）')
    ap.add_argument('--no-reinfer', action='store_true',
                    help='跳过基于三角化深度的第 2 轮 MRF 再推理（仅测试对比用）')
    args = ap.parse_args(argv)

    t0 = time.time()
    try:
        img_paths = _resolve_inputs(args.inputs)
    except FileNotFoundError as exc:
        print(str(exc))
        return 1
    if len(img_paths) < 2:
        print('至少需要 2 张图片进行多图重建（当前找到 %d 张）' % len(img_paths))
        return 1

    if args.out:
        out_dir = os.path.abspath(args.out)
    else:
        base_dir = (os.path.abspath(args.inputs[0])
                    if args.inputs and os.path.isdir(args.inputs[0])
                    else os.path.dirname(img_paths[0]))
        out_dir = os.path.join(base_dir, 'multi_output')
    os.makedirs(out_dir, exist_ok=True)

    params_dir = args.params or utils.find_params_dir()
    _log('参数目录: %s' % params_dir)
    P = utils.load_params(params_dir)

    # ---- 第 1 步：单图 MRF 推理 + SIFT 特征提取 ----
    views = []
    feats = []
    stems = []
    for idx, path in enumerate(img_paths):
        D = dict(utils.DEFAULTS)
        img = utils.imread(path)
        fname = os.path.basename(path)
        stem = os.path.splitext(fname)[0]
        stems.append(stem)
        _log('[%d/%d] 单图 MRF 推理: %s (%dx%d)' % (idx + 1, len(img_paths), fname, img.shape[1], img.shape[0]))
        v = infer_single_view(img, P, D)
        v['fname'] = fname
        v['stem'] = stem
        pts, des = detect_sift_features(img)
        views.append(v)
        feats.append((pts, des))
        fd = v['fit_depth']
        _log('    FitDepth [min=%.2f, med=%.2f, max=%.2f], SIFT=%d, %.1f 秒'
             % (float(np.min(fd)), float(np.median(fd)), float(np.max(fd)),
                len(pts), time.time() - t0))

    # ---- 第 2 步：图对几何、Bundle Adjustment、尺度拟合与遮挡精化 ----
    _log('\n开始多视角配对几何与遮挡精化...')
    pair_results = []
    if args.pairs:
        try:
            pair_list = _parse_pairs_arg(args.pairs, stems)
        except ValueError as exc:
            print(str(exc))
            return 1
        for i, j in pair_list:
            _log('  配对 %s <-> %s:' % (stems[i], stems[j]))
            res = reconstruct_pair(views[i], views[j], feats[i], feats[j],
                                   min_inliers=args.min_inliers, log_fn=_log)
            if res is not None:
                pair_results.append((i, j, res))
            else:
                _log('    [警告] 配对失败（内点不足或几何退化）')
    else:
        pair_results = _select_pairs_auto(views, feats, min_inliers=args.min_inliers)

    # ---- 第 3 步：构建连通生成树与世界位姿链式复合 ----
    n_views = len(views)
    # 按有效内点数降序选取最大生成树（同连通分量内部不形成矛盾环）
    sorted_edges = sorted(pair_results, key=lambda x: len(x[2]['l1']), reverse=True)
    parent = list(range(n_views))

    def _find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    tree_edges = []
    for i, j, res in sorted_edges:
        ri, rj = _find(i), _find(j)
        if ri != rj:
            parent[rj] = ri
            tree_edges.append((i, j, res))

    # 选择含视图 0（若 0 孤立则选最大连通分量中编号最小者）作为世界原点
    comps = {}
    for idx in range(n_views):
        comps.setdefault(_find(idx), []).append(idx)
    anchor_comp = max(comps.values(), key=lambda c: (0 in c, len(c), -min(c)))
    anchor = 0 if 0 in anchor_comp else min(anchor_comp)

    adj = {k: [] for k in range(n_views)}
    for i, j, res in tree_edges:
        adj[i].append((j, res, True))
        adj[j].append((i, res, False))

    poses = {anchor: (np.eye(3, dtype=np.float64), np.zeros(3, dtype=np.float64), 1.0)}
    q = deque([anchor])
    while q:
        u = q.popleft()
        Ru, Tu, su = poses[u]
        for v_idx, res, fwd in adj[u]:
            if v_idx in poses:
                continue
            Rv, Tv, sv = _compose_relative_pose(Ru, Tu, su, res, forward=fwd)
            poses[v_idx] = (Rv, Tv, sv)
            q.append(v_idx)

    skipped = [stems[k] for k in range(n_views) if k not in poses]

    # ---- 第 4 步：累积多视角三角化约束，执行第 2 轮 MRF 再推理 ----
    tri_acc = {k: {'rays': [], 'depths': [], 'sups': []} for k in poses}
    for i, j, res in pair_results:
        if i in poses and j in poses:
            # view i 局部约束：depth_local = l1 / s1
            r_g1, c_g1 = pixel_to_grid_rc(res['pts1'], views[i]['H'], views[i]['W'])
            tri_acc[i]['rays'].append(res['r1'])
            tri_acc[i]['depths'].append(res['l1'] / max(res['s1'], 1e-6))
            tri_acc[i]['sups'].append(views[i]['sup'][r_g1, c_g1])

            # view j 局部约束：depth_local = l2 / s2
            r_g2, c_g2 = pixel_to_grid_rc(res['pts2'], views[j]['H'], views[j]['W'])
            tri_acc[j]['rays'].append(res['r2'])
            tri_acc[j]['depths'].append(res['l2'] / max(res['s2'], 1e-6))
            tri_acc[j]['sups'].append(views[j]['sup'][r_g2, c_g2])

    if not args.no_reinfer:
        _log('\n基于多视角三角化深度执行 MRF 再推理...')
        for k in sorted(poses.keys()):
            v = views[k]
            if not tri_acc[k]['rays']:
                continue
            t_rays = np.vstack(tri_acc[k]['rays'])
            t_deps = np.concatenate(tri_acc[k]['depths'])
            t_sups = np.concatenate(tri_acc[k]['sups'])
            valid = ((t_sups > 0) & np.isfinite(t_deps)
                     & (t_deps > 0.1) & (t_deps < v['farest']))
            if np.any(valid):
                t_rays = t_rays[valid]
                t_deps = t_deps[valid]
                t_sups = t_sups[valid]
                thresh = 0.1 * len(t_deps)
                fit_new, ray_new, ray_ori_new, info_new = run_complete_mrf(
                    v['D'], v['img'], v['raw_depth'], v['med_sup'],
                    v['sup'], v['sup_ori'], v['text_sup'], v['sup2'],
                    v['table'], v['sup_size'],
                    tri_rays=t_rays, tri_depths=t_deps, tri_sups=t_sups,
                    tri_count_thresh=thresh, return_info=True)
                v['fit_depth'] = fit_new
                v['ray'] = ray_new
                v['ray_ori'] = ray_ori_new
                v['info'] = info_new
                _log('  [%s] 再推理 (%d 三角点) → FitDepth [%.2f, %.2f, %.2f], nan=%d'
                     % (v['stem'], len(t_deps), float(np.min(fit_new)),
                        float(np.median(fit_new)), float(np.max(fit_new)),
                        int(np.isnan(fit_new).sum())))

    # ---- 第 5 步：输出单图网格、scene.wrl 元模型与 combined.ply ----
    NegI = np.diag([1.0, 1.0, -1.0])
    from PIL import Image

    all_verts, all_cols, all_tris = [], [], []
    vert_offset = 0
    pose_summary = []

    scene_path = os.path.join(out_dir, 'scene.wrl')
    with open(scene_path, 'w', encoding='utf-8') as sfp:
        sfp.write('#VRML V2.0 utf8\n')
        sfp.write('NavigationInfo {\n  headlight TRUE\n  type ["FLY", "ANY"]}\n\n')
        sfp.write('Viewpoint {\n    position        0 0.0 0.0\n'
                  '    orientation     0 0 0 0\n    fieldOfView     0.7\n'
                  '    description "Original"}\n\n')

        for k in sorted(poses.keys()):
            v = views[k]
            Rk, Tk, scale_k = poses[k]
            stem = v['stem']
            D = v['D']

            # 局部网格坐标已乘上 scale_k（因此 scene.wrl 的 Transform 无需 scale 字段也能被 watch3D 正确渲染）
            rr = np.transpose(v['ray'], (1, 2, 0))                  # 55x305x3
            pos3 = (scale_k * v['fit_depth'])[..., None] * rr
            pos3[..., 2] = -pos3[..., 2]                            # VRML -Z 约定
            tc = rr[..., :2] / rr[..., 2:3]
            tex3 = np.stack([tc[..., 0] / D['a_default'] + D['Ox_default'],
                             tc[..., 1] / D['b_default'] + D['Oy_default']], axis=-1)
            pos = np.transpose(pos3, (2, 0, 1))                     # 3x55x305
            tex = np.transpose(tex3, (2, 0, 1))                     # 2x55x305

            verts, uvs, tris = build_mesh(pos, tex, v['sup_ori'])
            wrl_name = stem + '_mesh'
            write_wrl(os.path.join(out_dir, wrl_name + '.wrl'), wrl_name, verts, uvs, tris)
            write_ply(os.path.join(out_dir, wrl_name + '.ply'), verts, tris)
            Image.fromarray(v['img']).save(os.path.join(out_dir, wrl_name + '.jpg'), quality=95)
            np.save(os.path.join(out_dir, stem + '_depth.npy'), v['fit_depth'])
            Image.fromarray(_colorize_depth(v['fit_depth'], (v['H'], v['W']))).save(
                os.path.join(out_dir, stem + '_depth.png'))

            # VRML 世界变换：NegI @ R @ NegI, NegI @ T
            R_wrl = NegI @ Rk @ NegI
            T_wrl = NegI @ Tk
            axis, ang = _rodrigues_axis_angle(R_wrl)

            sfp.write('Transform {\n'
                      '  translation %.6f %.6f %.6f\n'
                      '  children [\n'
                      '    Transform {\n'
                      '      rotation %.6f %.6f %.6f %.6f\n'
                      '      children [ Inline { url "%s.wrl" } ]\n'
                      '    }\n'
                      '  ]\n'
                      '}\n' % (T_wrl[0], T_wrl[1], T_wrl[2],
                                axis[0], axis[1], axis[2], ang, wrl_name))

            # 合并网格与顶点采样色（同样位于 VRML 世界坐标）
            vw = (R_wrl @ verts.T).T + T_wrl[None, :]
            cu = np.clip(np.round(uvs[:, 0] * (v['W'] - 1)).astype(np.int64), 0, v['W'] - 1)
            cv_px = np.clip(np.round((1.0 - uvs[:, 1]) * (v['H'] - 1)).astype(np.int64), 0, v['H'] - 1)
            cols = v['img'][cv_px, cu]
            all_verts.append(vw)
            all_cols.append(cols)
            all_tris.append(tris + vert_offset)
            vert_offset += len(vw)

            pose_summary.append({
                'name': v['fname'],
                'scale': round(scale_k, 5),
                'T': [round(float(x), 4) for x in Tk],
                'R': [[round(float(x), 6) for x in row] for row in Rk],
                'fit_depth_min': round(float(np.min(v['fit_depth'])), 3),
                'fit_depth_median': round(float(np.median(v['fit_depth'])), 3),
                'fit_depth_max': round(float(np.max(v['fit_depth'])), 3),
            })
            _log('  [%s] scale=%.4f T=[%.3f, %.3f, %.3f]'
                 % (v['stem'], scale_k, Tk[0], Tk[1], Tk[2]))

    ply_path = os.path.join(out_dir, 'combined.ply')
    _write_combined_ply(ply_path, np.vstack(all_verts), np.vstack(all_cols), np.vstack(all_tris))

    summary_path = os.path.join(out_dir, 'reconstruction_info.json')
    with open(summary_path, 'w', encoding='utf-8') as fp:
        json.dump({
            'anchor': stems[anchor],
            'stitched': pose_summary,
            'skipped': skipped,
            'elapsed_sec': round(time.time() - t0, 2),
        }, fp, ensure_ascii=False, indent=2)

    if skipped:
        _log('\n[注意] 以下图片与主连通图未匹配成功，已跳过拼接: %s' % ', '.join(skipped))
    _log('\n完成！总耗时 %.1f 秒' % (time.time() - t0))
    _log('合并彩色网格: %s' % ply_path)
    _log('VRML 元模型:  %s（可用 watch3D.py 查看）' % scene_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
