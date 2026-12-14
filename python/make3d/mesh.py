# -*- coding: utf-8 -*-
"""相机光线、3D 位置、纹理坐标与 WRL 网格输出。

对应：Camera/GenerateRay.m、Camera/im_cr2w_cr.m、ReportPlaneParaMRF_Conditioned.m
中的 Position3DFited/PositionTex 计算，以及 Rendering/WrlFacestHroiReduce.cpp
的边界顶点/三角面生成与 VRML 输出。
"""
import numpy as np

__all__ = ['generate_rays', 'positions_and_texcoords', 'build_mesh', 'write_wrl']


def generate_rays(D):
    """GenerateRay(305, 55, 'center', a, b, Ox, Oy) → (55, 305, 3) 单位光线。"""
    a, b = D['a_default'], D['b_default']
    ox, oy = D['Ox_default'], D['Oy_default']
    Xg, Yg = np.meshgrid(np.arange(1, D['HoriXNuDepth'] + 1),
                         np.arange(D['VertYNuDepth'], 0, -1))
    rx = a * ((Xg - 0.5) / D['HoriXNuDepth'] - ox)
    ry = b * ((Yg - 0.5) / D['VertYNuDepth'] - oy)
    rz = np.ones_like(rx)
    norm = np.sqrt(rx ** 2 + ry ** 2 + rz ** 2)
    return np.stack([rx / norm, ry / norm, rz / norm], axis=-1)


def positions_and_texcoords(D, depth):
    """→ (pos 3x55x305, tex 2x55x305)。pos 的 z 已取负（与原版一致）。"""
    R = generate_rays(D)
    pos = depth[..., None] * R              # 55x305x3
    pos = np.transpose(pos, (2, 0, 1))
    pos[2] = -pos[2]                        # Position3DFited(3,:) = -...

    u = R[..., 0] / R[..., 2] / D['a_default'] + D['Ox_default']
    v = R[..., 1] / R[..., 2] / D['b_default'] + D['Oy_default']
    tex = np.stack([u, v], axis=0)          # 2x55x305
    return pos, tex


def build_mesh(pos, tex, sup):
    """WrlFacestHroiReduce 的移植：边界顶点 + 三角面。

    sup: 55x305（天空为 0，其余为超像素标签）。
    返回 (vertices Nx3, uvs Nx2, triangles Mx3)。
    """
    vr, hr = sup.shape
    maxV = vr * hr
    supf = sup.ravel(order='F')

    index = np.full(maxV, -2, dtype=np.int64)
    valid = np.zeros(maxV, dtype=np.int64)
    ind_count = 0

    for k in range(hr):
        cptr = vr * k
        cptr_mark = cptr
        for i in range(vr):
            center = int(supf[cptr])
            if center == 0 and i != vr - 1:
                index[cptr] = -1
            elif (k != 0 and k != hr - 1 and i != 0 and i != vr - 1 and
                  int(supf[cptr + 1]) == center and int(supf[cptr - 1]) == center and
                  int(supf[cptr + vr]) == center and int(supf[cptr - vr]) == center):
                pass                                    # 内部点：不分配顶点
            else:
                if (k != 0 and k != hr - 1 and i != 0 and
                        int(supf[cptr + vr]) == center and
                        int(supf[cptr - vr]) == center):
                    mark = index[cptr - vr]
                else:
                    mark = ind_count
                    valid[ind_count] = cptr
                    ind_count += 1
                for j in range(cptr_mark, cptr + 1):
                    if index[j] == -2:
                        index[j] = mark
                cptr_mark = cptr + 1
            cptr += 1

    # 三角面（2x2 网格单元）
    tris = []
    cptr = 0
    for k in range(hr - 1):
        for i in range(vr - 1):
            a0, a1 = index[cptr], index[cptr + 1]
            b0, b1 = index[cptr + vr], index[cptr + vr + 1]
            if int(supf[cptr]) == int(supf[cptr + vr + 1]):
                if not (a0 == a1 or a0 == b1 or a1 == b1):
                    if a0 != -1 and a1 != -1 and b1 != -1:
                        tris.append((a0, a1, b1))
                if not (a0 == b1 or b0 == b1 or b0 == a0):
                    if a0 != -1 and b1 != -1 and b0 != -1:
                        tris.append((a0, b1, b0))
            else:
                if not (a0 == a1 or a0 == b0 or a1 == b0):
                    if a0 != -1 and a1 != -1 and b0 != -1:
                        tris.append((a0, a1, b0))
                if not (a1 == b1 or b0 == b1 or b0 == a1):
                    if a1 != -1 and b1 != -1 and b0 != -1:
                        tris.append((a1, b1, b0))
            cptr += 1

    vv = valid[:ind_count]
    vertices = np.stack([pos[0].ravel(order='F')[vv],
                         pos[1].ravel(order='F')[vv],
                         pos[2].ravel(order='F')[vv]], axis=1)
    uvs = np.stack([tex[0].ravel(order='F')[vv],
                    tex[1].ravel(order='F')[vv]], axis=1)
    triangles = np.asarray(tris, dtype=np.int64).reshape(-1, 3)
    return vertices, uvs, triangles


def write_wrl(wrl_path, img_name, vertices, uvs, triangles, grid=False):
    """写出 VRML2 文件（格式与官方 mex 完全一致，可被 watch3D.py 读取）。"""
    with open(wrl_path, 'w', encoding='utf-8') as fp:
        fp.write('#VRML V2.0 utf8\n')
        fp.write('NavigationInfo {\n  headlight TRUE\n  type ["FLY", "ANY"]}\n\n')
        fp.write('Viewpoint {\n    position        0 0.0 0.0\n'
                 '    orientation     0 0 0 0\n    fieldOfView     0.7\n'
                 '    description "Original"}\n\n')
        fp.write('DEF Back1 Background {\ngroundColor [.3 .29 .27]\n'
                 'skyColor [0.31 0.54 0.76]}\n')
        fp.write('Shape{\n  appearance Appearance {\n')
        fp.write('   texture ImageTexture { url "./%s.jpg" }\n' % img_name)
        fp.write('  }\n  geometry IndexedFaceSet {\n    coord Coordinate {\n      point [ \n')
        for v in vertices:
            fp.write('        %.2f %.2f %.2f,\n' % (v[0], v[1], v[2]))
        fp.write('      ]\n    }\n    coordIndex [\n')
        for t in triangles:
            fp.write('              %d %d %d -1,\n' % (t[0], t[1], t[2]))
        fp.write('    ]\n    texCoord TextureCoordinate {\n      point [\n')
        for uv in uvs:
            fp.write('              %.4g %.4g,\n' % (uv[0], uv[1]))
        fp.write('        ]\n    }\n    texCoordIndex [\n')
        for t in triangles:
            fp.write('              %d %d %d -1,\n' % (t[0], t[1], t[2]))
        fp.write('    ]\n  }\n}\n')
        if grid:
            fp.write('Shape{\n  appearance Appearance { material Material '
                     '{emissiveColor 1 0 0  }}\n    geometry IndexedLineSet {\n')
            fp.write('    coord Coordinate {\n      point [ \n')
            for v in vertices:
                fp.write('        %.2f %.2f %.2f,\n' % (v[0], v[1], v[2]))
            fp.write('      ]\n    }\n')
            fp.write('    coordIndex [\n')
            for t in triangles:
                fp.write('              %d %d %d -1,\n' % (t[0], t[1], t[2]))
            fp.write('    ]\n  }\n}\n')


def write_ply(ply_path, vertices, triangles):
    """额外输出 PLY（便于 MeshLab/CloudCompare 查看）。"""
    with open(ply_path, 'w', encoding='utf-8') as fp:
        fp.write('ply\nformat ascii 1.0\n')
        fp.write('element vertex %d\n' % vertices.shape[0])
        fp.write('property float x\nproperty float y\nproperty float z\n')
        fp.write('element face %d\n' % triangles.shape[0])
        fp.write('property list uchar int vertex_indices\nend_header\n')
        for v in vertices:
            fp.write('%.6f %.6f %.6f\n' % (v[0], v[1], v[2]))
        for t in triangles:
            fp.write('3 %d %d %d\n' % (t[0], t[1], t[2]))
