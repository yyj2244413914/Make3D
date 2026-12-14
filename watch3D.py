#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
watch3D.py —— 在浏览器里预览 Make3D 生成的 .wrl (VRML2) 3D 模型

用法：
    python watch3D.py <路径.wrl>      指定要看的模型
    python watch3D.py                 自动打开当前目录下最新的 .wrl

支持两种 .wrl：
    1) 单图网格（WrlFacestHroiReduce 格式，含 coord/coordIndex/texCoord）
    2) 多图元模型 scene.wrl（Transform { translation, rotation } + Inline 引用子网格）——
       自动读取 Inline 指向的各子网格与贴图，按位姿摆进同一场景，贴图采样为顶点色。

原理：
    生成一个「自包含」的 HTML（内嵌本地 three.js + 模型 + 照片贴图 + 专用解析器），
    用默认浏览器打开。零外部依赖、离线可用、无需插件、无需联网。
"""
import os
import re
import sys
import glob
import json
import gzip
import base64
import html as _html
import webbrowser

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
VIEWER_DIR = os.path.join(SCRIPT_DIR, 'viewer')


def find_viewer_dir():
    """在脚本目录、上级目录、当前目录里找含 three.min.js 的 viewer 目录。"""
    cands = [
        VIEWER_DIR,
        os.path.join(os.path.dirname(SCRIPT_DIR), 'viewer'),
        os.path.join(os.getcwd(), 'viewer'),
    ]
    d = SCRIPT_DIR
    for _ in range(4):
        d = os.path.dirname(d)
        cands.append(os.path.join(d, 'viewer'))
    for c in cands:
        if os.path.isfile(os.path.join(c, 'three.min.js')):
            return c
    return None


def read_text(path):
    with open(path, 'rb') as f:
        raw = f.read()
    # 兼容被 gzip 压缩过的 wrl（Make3D 老代码在 Linux 上会 gzip 后当成 .wrl）
    if raw[:2] == b'\x1f\x8b':
        raw = gzip.decompress(raw)
    return raw.decode('utf-8', errors='replace')


def newest_wrl(directory):
    files = glob.glob(os.path.join(directory, '*.wrl'))
    files += glob.glob(os.path.join(directory, '*.WRL'))
    files += glob.glob(os.path.join(directory, '*.wrl.gz'))
    if not files:
        return None
    return max(files, key=os.path.getmtime)


def extract_texture_data_url(wrl_text, wrl_dir):
    """把 wrl 里引用的贴图（一般就在 wrl 同目录）转成 data: URL，避免 file:// 加载受限。"""
    m = re.search(r'url\s+"([^"]+)"', wrl_text)
    if not m:
        return None
    rel = m.group(1).strip()
    path = os.path.normpath(os.path.join(wrl_dir, rel.replace('/', os.sep)))
    if not os.path.isfile(path):
        return None
    with open(path, 'rb') as f:
        raw = f.read()
    ext = os.path.splitext(path)[1].lower()
    mime = 'image/png' if ext == '.png' else 'image/jpeg'
    return 'data:%s;base64,%s' % (mime, base64.b64encode(raw).decode('ascii'))


def parse_scene_meta(text, base_dir):
    """解析多图元模型（Transform + Inline 结构），返回 [{wrl, tex, t, r}, ...]。

    scene.wrl 的结构（multi3d.py 写出）：
        Transform {
          translation Tx Ty Tz
          children [
            Transform {
              rotation ax ay az angle
              children [ Inline { url "stem_mesh.wrl" } ]
            }
          ]
        }
    每个顶层 Transform 是一张图。返回的 wrl/tex 已内嵌子网格文本与贴图 data URL。
    """
    entries = []
    cur = None
    for line in text.splitlines():
        s = line.strip()
        if s.startswith('Transform {') and not line.startswith(' '):
            cur = {'t': [0.0, 0.0, 0.0], 'r': [0.0, 0.0, 0.0, 0.0], 'url': None}
            entries.append(cur)
            continue
        if cur is None:
            continue
        if s.startswith('translation'):
            cur['t'] = [float(x) for x in s.split()[1:4]]
        elif s.startswith('rotation'):
            cur['r'] = [float(x) for x in s.split()[1:5]]
        elif 'Inline' in s:
            m = re.search(r'url\s+"([^"]+)"', s)
            if m:
                cur['url'] = m.group(1)

    out = []
    for e in entries:
        if not e['url']:
            continue
        p = os.path.normpath(os.path.join(base_dir, e['url'].replace('/', os.sep)))
        if not os.path.isfile(p):
            continue
        sub_text = read_text(p)
        sub_tex = extract_texture_data_url(sub_text, os.path.dirname(p))
        out.append({'wrl': sub_text, 'tex': sub_tex, 't': e['t'], 'r': e['r']})
    return out


def build_html(title, three_js, orbit_js, wrl_text, tex_url, meta=None):
    def esc_js(s):
        s = s.replace('</script', '<\\/script')
        return s

    tpl = _TEMPLATE
    tpl = tpl.replace('__TITLE__', _html.escape(title))
    tpl = tpl.replace('__THREE_JS__', esc_js(three_js))
    tpl = tpl.replace('__ORBIT_JS__', esc_js(orbit_js))
    tpl = tpl.replace('__META_JSON__', esc_js(json.dumps(meta)) if meta else 'null')
    tpl = tpl.replace('__TEX_URL__', json.dumps(tex_url) if tex_url else 'null')
    tpl = tpl.replace('__WRL_JSON__', esc_js(json.dumps(wrl_text)))
    return tpl


def main():
    if len(sys.argv) >= 2:
        wrl_path = sys.argv[1]
    else:
        wrl_path = newest_wrl(os.getcwd())
        if not wrl_path:
            print('未提供 .wrl 路径，且当前目录下没有 .wrl 文件。')
            print('用法: python watch3D.py <路径.wrl>')
            sys.exit(1)

    if not os.path.isfile(wrl_path):
        print('文件不存在: ' + wrl_path)
        sys.exit(1)

    wrl_path = os.path.abspath(wrl_path)
    wrl_dir = os.path.dirname(wrl_path)
    wrl_text = read_text(wrl_path)
    title = os.path.basename(wrl_path)

    meta = None
    tex_url = None
    if 'Inline' in wrl_text:
        meta = parse_scene_meta(wrl_text, wrl_dir)
        if not meta:
            print('警告：检测到元模型（Inline），但没找到可读的子网格文件。')
            print('请确认 scene.wrl 同目录下有对应的 *_mesh.wrl。')
    else:
        tex_url = extract_texture_data_url(wrl_text, wrl_dir)

    viewer_dir = find_viewer_dir()
    if not viewer_dir:
        print('错误：找不到 viewer/three.min.js。')
        print('请把 watch3D.py 和 viewer/ 文件夹放在同一目录，或从那里运行。')
        sys.exit(1)
    three_js = read_text(os.path.join(viewer_dir, 'three.min.js'))
    orbit_js = read_text(os.path.join(viewer_dir, 'OrbitControls.js'))

    html = build_html(title, three_js, orbit_js, wrl_text, tex_url, meta=meta)

    out = os.path.splitext(wrl_path)[0] + '.viewer.html'
    with open(out, 'w', encoding='utf-8') as f:
        f.write(html)

    url = 'file:///' + out.replace('\\', '/')
    webbrowser.open(url)
    print('已生成: ' + out)
    if meta:
        print('多图元模型: %d 个子网格已内嵌' % len(meta))
    else:
        print('贴图: ' + ('已内嵌 (%d 字节 base64)' % len(tex_url) if tex_url else '未找到贴图，将显示纯色'))
    print('已在浏览器打开（若没自动弹出，手动双击该 html 文件即可）。')


_TEMPLATE = r'''<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__ · Make3D Viewer</title>
<style>
  html,body{margin:0;height:100%;overflow:hidden;background:#17171c;font-family:"Microsoft YaHei",sans-serif;}
  #hint{position:fixed;left:12px;top:10px;z-index:10;color:#ddd;background:rgba(0,0,0,.55);padding:6px 12px;border-radius:8px;font-size:13px;pointer-events:none;max-width:80vw;}
  #hint b{color:#7fd1ff;}
</style>
</head>
<body>
<div id="hint"><b>__TITLE__</b>&nbsp;&nbsp;左键旋转 · 滚轮缩放 · 右键平移</div>
<script>__THREE_JS__</script>
<script>__ORBIT_JS__</script>
<script>
(function () {
  var WRL = __WRL_JSON__;
  var TEX_URL = __TEX_URL__;
  var META = __META_JSON__;

  function hint(msg) {
    var el = document.getElementById('hint');
    if (el) el.textContent = msg;
  }

  // 专门解析 Make3D 写出的 VRML2 结构
  function parseMake3DWrl(text) {
    var s = String(text).replace(/\r/g, '');

    function grab(startMarker, from) {
      var i = s.indexOf(startMarker, from || 0);
      if (i < 0) return null;
      var start = i + startMarker.length;
      var end = s.indexOf(']', start);
      if (end < 0) return null;
      return s.substring(start, end);
    }

    var coordIdx = s.indexOf('coord Coordinate');
    if (coordIdx < 0) return null;
    var vertStr = grab('point [', coordIdx);
    if (!vertStr) return null;
    var positions = [];
    vertStr.split(',').forEach(function (tok) {
      var t = tok.trim();
      if (!t) return;
      var p = t.split(/\s+/);
      if (p.length < 3) return;
      var x = parseFloat(p[0]), y = parseFloat(p[1]), z = parseFloat(p[2]);
      if (isFinite(x) && isFinite(y) && isFinite(z)) positions.push(x, y, z);
    });
    var vCount = positions.length / 3;
    if (vCount === 0) return null;

    var triStr = grab('coordIndex [', 0);
    if (!triStr) return null;
    var indices = [];
    triStr.split(',').forEach(function (tok) {
      var t = tok.trim();
      if (!t) return;
      var p = t.split(/\s+/);
      if (p.length < 3) return;
      var a = parseInt(p[0], 10), b = parseInt(p[1], 10), c = parseInt(p[2], 10);
      if (isFinite(a) && isFinite(b) && isFinite(c) &&
          a >= 0 && b >= 0 && c >= 0 &&
          a < vCount && b < vCount && c < vCount) {
        indices.push(a, b, c);
      }
    });
    if (indices.length === 0) return null;

    var uvs = null;
    var tcIdx = s.indexOf('texCoord TextureCoordinate');
    if (tcIdx >= 0) {
      var uvStr = grab('point [', tcIdx);
      if (uvStr) {
        var tmp = [];
        uvStr.split(',').forEach(function (tok) {
          var t = tok.trim();
          if (!t) return;
          var p = t.split(/\s+/);
          if (p.length < 2) return;
          var u = parseFloat(p[0]), v = parseFloat(p[1]);
          if (isFinite(u) && isFinite(v)) tmp.push(u, v);
        });
        if (tmp.length === vCount * 2) uvs = tmp;
      }
    }

    var texUrl = null;
    var m = /url\s+"([^"]+)"/.exec(s);
    if (m) texUrl = m[1];

    return { positions: positions, indices: indices, uvs: uvs, texUrl: texUrl, vertexCount: vCount };
  }

  var scene = new THREE.Scene();
  scene.background = new THREE.Color(0x17171c);

  var camera = new THREE.PerspectiveCamera(55, window.innerWidth / window.innerHeight, 0.0001, 1000000);
  camera.position.set(0, 0.5, 3);

  var renderer = new THREE.WebGLRenderer({ antialias: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.setSize(window.innerWidth, window.innerHeight);
  document.body.appendChild(renderer.domElement);

  var controls = new THREE.OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.dampingFactor = 0.08;

  scene.add(new THREE.AmbientLight(0xffffff, 0.75));
  var d1 = new THREE.DirectionalLight(0xffffff, 0.8); d1.position.set(1, 1.2, 1.5); scene.add(d1);
  var d2 = new THREE.DirectionalLight(0xffffff, 0.35); d2.position.set(-1.5, -1, -1); scene.add(d2);

  function fitCamera(geo) {
    geo.computeBoundingBox();
    var box = geo.boundingBox;
    var size = box.getSize(new THREE.Vector3()).length() || 1;
    var center = box.getCenter(new THREE.Vector3());
    camera.near = Math.max(size / 1000, 0.0001);
    camera.far = size * 200;
    camera.position.copy(center).add(new THREE.Vector3(0, size * 0.35, size * 1.15));
    controls.target.copy(center);
    camera.lookAt(center);
  }

  // 从贴图（data URL）采样顶点色：返回 sampler(u,v)，失败返回 null
  function loadSampler(dataUrl, cb) {
    if (!dataUrl) { cb(null); return; }
    var img = new Image();
    img.onload = function () {
      var c = document.createElement('canvas');
      c.width = img.width; c.height = img.height;
      var ctx = c.getContext('2d');
      ctx.drawImage(img, 0, 0);
      var d = ctx.getImageData(0, 0, img.width, img.height).data;
      cb(function (u, v) {
        var x = Math.min(Math.max(Math.round(u * (img.width - 1)), 0), img.width - 1);
        var y = Math.min(Math.max(Math.round((1 - v) * (img.height - 1)), 0), img.height - 1);
        var i = (y * img.width + x) * 4;
        return [d[i] / 255, d[i + 1] / 255, d[i + 2] / 255];
      });
    };
    img.onerror = function () { cb(null); };
    img.src = dataUrl;
  }

  function buildSingleScene() {
    var data = parseMake3DWrl(WRL);
    if (!data) {
      hint('解析失败：WRL 为空或没有找到顶点/三角面数据。');
      return;
    }
    var geo = new THREE.BufferGeometry();
    geo.setAttribute('position', new THREE.Float32BufferAttribute(data.positions, 3));
    if (data.uvs) geo.setAttribute('uv', new THREE.Float32BufferAttribute(data.uvs, 2));
    geo.setIndex(data.indices);
    geo.computeVertexNormals();

    var mat = new THREE.MeshStandardMaterial({
      color: 0xffffff,
      side: THREE.DoubleSide,
      flatShading: true,
      roughness: 0.95,
      metalness: 0.0
    });
    scene.add(new THREE.Mesh(geo, mat));

    var texSrc = TEX_URL || data.texUrl || null;
    if (texSrc) {
      new THREE.TextureLoader().load(
        texSrc,
        function (tex) {
          tex.flipY = true;
          mat.map = tex;
          mat.color.set(0xffffff);
          mat.needsUpdate = true;
        },
        undefined,
        function () {
          mat.color.set(0x9fb4c7);
          hint('贴图加载失败，显示纯色。');
        }
      );
    } else {
      mat.color.set(0x9fb4c7);
    }
    fitCamera(geo);
    hint(document.getElementById('hint').textContent + '   [ ' + data.vertexCount + ' 顶点 / ' +
         (data.indices.length / 3) + ' 三角面' + (texSrc ? ' / 有贴图' : ' / 无贴图') + ' ]');
  }

  function buildMetaScene() {
    // 先把每个子网格的贴图采样器准备好（异步），再统一拼装
    var parts = new Array(META.length);
    var pending = META.length;
    META.forEach(function (entry, ei) {
      loadSampler(entry.tex || null, function (sampler) {
        parts[ei] = sampler;
        if (--pending === 0) finish();
      });
    });

    function finish() {
      var allPos = [], allCol = [], allIdx = [], base = 0, nSub = 0;
      META.forEach(function (entry, ei) {
        var data = parseMake3DWrl(entry.wrl);
        if (!data) return;
        var sampler = parts[ei];
        // 位姿：rotation（轴角）+ translation
        var rot = entry.r || [0, 0, 0, 0];
        var ax = rot.slice(0, 3), ang = rot[3] || 0;
        var axl = Math.sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
        var q = new THREE.Quaternion();
        if (isFinite(ang) && Math.abs(ang) > 1e-9 && axl > 1e-9) {
          q.setFromAxisAngle(new THREE.Vector3(ax[0] / axl, ax[1] / axl, ax[2] / axl), ang);
        }
        var tl = entry.t || [0, 0, 0];
        var m = new THREE.Matrix4().compose(
          new THREE.Vector3(tl[0], tl[1], tl[2]), q, new THREE.Vector3(1, 1, 1));
        var n = data.vertexCount;
        for (var i = 0; i < n; i++) {
          var p = new THREE.Vector3(data.positions[i * 3], data.positions[i * 3 + 1],
                                   data.positions[i * 3 + 2]).applyMatrix4(m);
          allPos.push(p.x, p.y, p.z);
          if (sampler && data.uvs) {
            var c = sampler(data.uvs[i * 2], data.uvs[i * 2 + 1]);
            allCol.push(c[0], c[1], c[2]);
          } else {
            allCol.push(0.62, 0.7, 0.78);
          }
        }
        for (var j = 0; j < data.indices.length; j++) allIdx.push(data.indices[j] + base);
        base += n;
        nSub++;
      });
      if (allIdx.length === 0) {
        hint('元模型解析失败：没有找到子网格顶点数据。');
        return;
      }
      var geo = new THREE.BufferGeometry();
      geo.setAttribute('position', new THREE.Float32BufferAttribute(allPos, 3));
      geo.setAttribute('color', new THREE.Float32BufferAttribute(allCol, 3));
      geo.setIndex(allIdx);
      geo.computeVertexNormals();
      var mat = new THREE.MeshStandardMaterial({
        vertexColors: true,
        side: THREE.DoubleSide,
        flatShading: true,
        roughness: 0.95,
        metalness: 0.0
      });
      scene.add(new THREE.Mesh(geo, mat));
      fitCamera(geo);
      hint(document.getElementById('hint').textContent + '   [ ' + nSub + ' 张图 / ' + base +
           ' 顶点 / ' + (allIdx.length / 3) + ' 三角面 ]');
    }
  }

  if (META) {
    buildMetaScene();
  } else {
    buildSingleScene();
  }

  window.addEventListener('resize', function () {
    camera.aspect = window.innerWidth / window.innerHeight;
    camera.updateProjectionMatrix();
    renderer.setSize(window.innerWidth, window.innerHeight);
  });

  (function animate() {
    requestAnimationFrame(animate);
    controls.update();
    renderer.render(scene, camera);
  })();
})();
</script>
</body>
</html>
'''

if __name__ == '__main__':
    main()
