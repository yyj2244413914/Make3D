# -*- coding: utf-8 -*-
"""Make3D Python 复现 —— 与 MATLAB 行为对齐的工具函数与默认参数。

所有函数都尽量 1:1 复刻 MATLAB 原版的行为（conv2/边缘复制、prctile、mode、
imdilate 结构元、rgb2ycbcr 等），因为特征必须与官方学习参数严格一致。
"""
import os
import numpy as np
from PIL import Image
from scipy import ndimage

# ---------------------------------------------------------------------------
# 默认参数（对应 SetupDefault_New.m）
# ---------------------------------------------------------------------------
DEFAULTS = dict(
    SegVertYSize=900, SegHoriXSize=1200,
    VertYNuPatch=55, HoriXNuPatch=61,
    VertYNuDepth=55, HoriXNuDepth=305,
    TrainVerYSize=1704, TrainHoriXSize=2272,
    PopUpHoriX=800, PopUpVertY=600,
    batchSize=10, NuRow_default=55, WeiBatchSize=5,
    Horizon=0.5,
    sigm=0.5, k=100.0, minp=100.0,
    SmallThre=5,
    PpmOption=1,
    fx=2407.3312729885838,
    fy=2400.2091651084,
    Ox=1110.7122391785729,
    Oy=833.72104535435108,
    GroundThreshold=0.5,
    SkyThreshold=1.0,
)
# a_default / b_default / Ox_default / Oy_default（依赖 fx/fy/Ox/Oy 计算）
DEFAULTS['a_default'] = DEFAULTS['TrainHoriXSize'] / DEFAULTS['fx']
DEFAULTS['b_default'] = DEFAULTS['TrainVerYSize'] / DEFAULTS['fy']
DEFAULTS['Ox_default'] = 1.0 - DEFAULTS['Ox'] / DEFAULTS['TrainHoriXSize']
DEFAULTS['Oy_default'] = 1.0 - DEFAULTS['Oy'] / DEFAULTS['TrainVerYSize']
# 3 个分割尺度（gen_Sup_efficient.m: scale=[0.8 1.6 5]）
SEG_SCALES = [0.8, 1.6, 5.0]


def imread(path):
    """读图（RGBA 转 RGB、非 RGB 转换），返回 uint8 HxWx3。"""
    img = Image.open(path)
    if img.mode == 'RGBA':
        bg = Image.new('RGB', img.size, (255, 255, 255))
        bg.paste(img, mask=img.split()[3])
        img = bg
    elif img.mode != 'RGB':
        img = img.convert('RGB')
    return np.asarray(img, dtype=np.uint8)


def imresize(a, out_shape, mode='nearest'):
    """MATLAB imresize(a, [H W], mode) 的精确移植（uint8 图像）。

    nearest : src = round((k+0.5)*in/out - 0.5) = floor((k+0.5)*in/out)，越界裁剪
    bilinear: u = (k+0.5)*in/out - 0.5，双线性插值（u 裁剪到 [0, in-1]）。
              注意：不含 MATLAB 缩小时的抗锯齿（本管线 bilinear 只用于放大）。
    """
    a = np.asarray(a)
    H, W = a.shape[:2]
    Ho, Wo = out_shape
    if mode == 'nearest':
        sy, sx = Ho / H, Wo / W
        uy = np.arange(1, Ho + 1) / sy + 0.5 * (1.0 - 1.0 / sy)
        ux = np.arange(1, Wo + 1) / sx + 0.5 * (1.0 - 1.0 / sx)
        ii = np.clip(np.floor(uy + 0.5).astype(np.int64), 1, H) - 1
        jj = np.clip(np.floor(ux + 0.5).astype(np.int64), 1, W) - 1
        return a[np.ix_(ii, jj)]
    # bilinear
    ys = np.clip((np.arange(Ho) + 0.5) * H / Ho - 0.5, 0.0, H - 1.0)
    xs = np.clip((np.arange(Wo) + 0.5) * W / Wo - 0.5, 0.0, W - 1.0)
    y0 = np.floor(ys).astype(np.int64)
    x0 = np.floor(xs).astype(np.int64)
    y1 = np.minimum(y0 + 1, H - 1)
    x1 = np.minimum(x0 + 1, W - 1)
    fy = (ys - y0)[:, None]
    fx = (xs - x0)[None, :]
    if a.ndim == 2:
        out = ((1 - fy) * ((1 - fx) * a[np.ix_(y0, x0)] + fx * a[np.ix_(y0, x1)])
               + fy * ((1 - fx) * a[np.ix_(y1, x0)] + fx * a[np.ix_(y1, x1)]))
    else:
        out = np.empty((Ho, Wo, a.shape[2]), dtype=np.float64)
        for c in range(a.shape[2]):
            ch = a[..., c].astype(np.float64)
            out[..., c] = ((1 - fy) * ((1 - fx) * ch[np.ix_(y0, x0)] + fx * ch[np.ix_(y0, x1)])
                           + fy * ((1 - fx) * ch[np.ix_(y1, x0)] + fx * ch[np.ix_(y1, x1)]))
    if a.dtype == np.uint8:
        out = np.clip(np.floor(out + 0.5), 0, 255).astype(np.uint8)
    return out


def imresize_labels(a, out_shape):
    """标签图（整数）的 'nearest' 下采样（与 MATLAB imresize 'nearest' 完全一致）。"""
    H, W = a.shape[:2]
    Ho, Wo = out_shape
    sy, sx = Ho / H, Wo / W
    uy = np.arange(1, Ho + 1) / sy + 0.5 * (1.0 - 1.0 / sy)
    ux = np.arange(1, Wo + 1) / sx + 0.5 * (1.0 - 1.0 / sx)
    ii = np.clip(np.floor(uy + 0.5).astype(np.int64), 1, H) - 1
    jj = np.clip(np.floor(ux + 0.5).astype(np.int64), 1, W) - 1
    return a[np.ix_(ii, jj)]


def mround(x):
    """MATLAB round()：0.5 远离零四舍五入。"""
    return np.floor(np.asarray(x) + 0.5).astype(np.int64)


def _cubic_kernel(x):
    """MATLAB imresize 的 Keys 三次卷积核（a=-0.5）。"""
    absx = np.abs(x)
    absx2 = absx * absx
    absx3 = absx2 * absx
    return ((1.5 * absx3 - 2.5 * absx2 + 1.0) * (absx <= 1.0)
            + (-0.5 * absx3 + 2.5 * absx2 - 4.0 * absx + 2.0)
            * ((absx > 1.0) & (absx <= 2.0)))


def _resize_contributions(in_len, out_len, scale):
    """matlab.images.internal.resize.contributions 的移植。

    返回 (idx[k,:], w[k,:])：输出点 k 的输入像素索引（0 基）与归一化权重。
    """
    kernel_width = 4.0
    if scale < 1.0:                       # MATLAB 默认开抗锯齿
        kernel_width = kernel_width / scale
        kernel_scale = scale
    else:
        kernel_scale = 1.0
    u = np.arange(1, out_len + 1) / scale + 0.5 * (1.0 - 1.0 / scale)  # 1 基输入坐标
    left = np.floor(u - kernel_width / 2.0)
    P = int(np.ceil(kernel_width)) + 2
    idx = left[:, None] + np.arange(P)[None, :] + 1     # 1 基输入索引
    idx = np.clip(idx, 1, in_len).astype(np.int64)
    w = _cubic_kernel(kernel_scale * (idx - u[:, None]))
    w = w / w.sum(axis=1, keepdims=True)
    return idx - 1, w


def imresize_bicubic(a, out_shape):
    """MATLAB imresize(a, [H W])（默认 bicubic、含抗锯齿）的移植。

    与 MATLAB 一样先沿行（第 2 维）后沿列（第 1 维）可分卷积；uint8 输入按
    MATLAB 语义四舍五入回 uint8。
    """
    a = np.asarray(a)
    H, W = a.shape[:2]
    Ho, Wo = out_shape
    iy, wy = _resize_contributions(H, Ho, Ho / H)
    ix, wx = _resize_contributions(W, Wo, Wo / W)
    chs = [a] if a.ndim == 2 else [a[..., c] for c in range(a.shape[2])]
    outs = []
    for ch in chs:
        ch = ch.astype(np.float64)
        tmp = np.sum(wy[:, :, None] * ch[iy, :], axis=1)       # (Ho, W)
        out = np.sum(wx[None, :, :] * tmp[:, ix], axis=2)      # (Ho, Wo)
        outs.append(out)
    out = np.stack(outs, axis=-1) if len(outs) > 1 else outs[0]
    if a.dtype == np.uint8:
        out = np.clip(np.floor(out + 0.5), 0, 255).astype(np.uint8)
    return out


def rgb2ycbcr(img):
    """MATLAB rgb2ycbcr(uint8) 的等价实现：输出 0-255 整数标度（Y∈[16,235]、Cb/Cr∈[16,240]）。

    MATLAB 的 rgb2ycbcr 对 uint8 输入返回 uint8（四舍五入到整数）；
    calculateFilterBanks_old 再 double() 它，因此这里直接返回整数标度的 double。
    """
    img = np.asarray(img, dtype=np.float64)
    if img.max() > 1.0:
        img = img / 255.0
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    y = 16.0 + 65.481 * r + 128.553 * g + 24.966 * b
    cb = 128.0 - 37.797 * r - 74.203 * g + 112.0 * b
    cr = 128.0 + 112.0 * r - 93.786 * g - 18.214 * b
    y = np.floor(y + 0.5)
    cb = np.floor(cb + 0.5)
    cr = np.floor(cr + 0.5)
    return np.stack([y, cb, cr], axis=-1)


def conv2_same_replicate(img2d, kernel):
    """等价于 MATLAB: conv2(img, K, 'valid') 后再按 K 的尺寸对称复制边缘补回原尺寸。

    （所有滤波器核都是奇数尺寸，所以就是 valid 卷积 + 每边 (k-1)/2 的 edge 复制。）
    """
    from scipy.signal import convolve2d
    out = convolve2d(img2d, kernel, mode='valid')
    kh, kw = kernel.shape
    top = kh // 2
    left = kw // 2
    return np.pad(out, ((top, top), (left, left)), mode='edge')


def matlab_mode(values):
    """MATLAB mode()：出现次数最多的值，平手取最小。空数组返回 nan。"""
    values = np.asarray(values).ravel()
    if values.size == 0:
        return np.nan
    counts = np.bincount(values)
    return int(np.argmax(counts))


# ---------------------------------------------------------------------------
# 形态学结构元（对应 strel('disk'/'diamond'/'octagon')）
# ---------------------------------------------------------------------------
def strel_disk(r):
    y, x = np.mgrid[-r:r + 1, -r:r + 1]
    return (x * x + y * y) <= r * r


def strel_diamond(r):
    y, x = np.mgrid[-r:r + 1, -r:r + 1]
    return (np.abs(x) + np.abs(y)) <= r


def strel_octagon(r):
    y, x = np.mgrid[-r:r + 1, -r:r + 1]
    return (np.abs(x) <= r) & (np.abs(y) <= r) & (np.abs(x) + np.abs(y) <= r + r // 3)


def imdilate(binary, se):
    """MATLAB imdilate(binary, se)。"""
    return ndimage.binary_dilation(binary, structure=se)


def bwlabel4(binary):
    """MATLAB bwlabel(bw, 4)：4 连通域标记，编号与 MATLAB 完全一致（列优先首遇序）。

    scipy 按行优先编号，与 MATLAB（列优先）不同；这里先按行优先标号，
    再按列优先的首遇顺序重编号。
    """
    struct = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], dtype=bool)
    L, num = ndimage.label(binary, structure=struct)
    if num == 0:
        return L.astype(np.int64), 0
    flat = L.ravel(order='F')
    order = np.zeros(num + 1, dtype=np.int64)
    nxt = 1
    for v in flat:
        if v != 0 and order[v] == 0:
            order[v] = nxt
            nxt += 1
    return order[L], num


# ---------------------------------------------------------------------------
# 参数加载
# ---------------------------------------------------------------------------
def load_params(params_dir):
    """加载 Parameters/ 下推理所需的全部 .mat。"""
    from scipy.io import loadmat

    def _load(name):
        d = loadmat(os.path.join(params_dir, name), squeeze_me=False)
        return {k: v for k, v in d.items() if not k.startswith('__')}

    p = {}
    p['thiRow'] = _load('Depth.mat')['thiRow']          # (525, 55)
    p['VarRow'] = _load('Var.mat')['VarRow']            # (525, 55)
    p['FeaMax'] = _load('FeaMax.mat')['FeaMax'].ravel()  # (104,)
    p['SFeaMax'] = _load('SFeaMax.mat')['SFeaMax'].ravel()  # (13,)
    p['gs'] = []
    for w in range(1, 12):
        d = _load('GrndSkyTheta_Train400_WeiBatNu%d.mat' % w)
        p['gs'].append({'thetaG': d['thetaG'], 'thetaS': d['thetaS']})  # (1,5) cell
    return p


def normalize_feamax(feamax, normalize=True):
    """FeaMax = 10.^floor(log10(FeaMax))（对应 NormalizeFlag=1）。"""
    if normalize:
        return 10.0 ** np.floor(np.log10(feamax))
    return np.ones_like(feamax, dtype=np.float64)


def find_params_dir():
    """按优先级找 Parameters 目录：环境变量 → 常见相对位置。"""
    env = os.environ.get('MAKE3D_PARAMS')
    cands = []
    if env:
        cands.append(env)
    here = os.path.dirname(os.path.abspath(__file__))
    cands += [
        os.path.join(os.path.dirname(here), 'matlab', 'Parameters'),
        os.path.join(here, '..', 'matlab', 'Parameters'),
        os.path.join(here, '..', '..', 'matlab', 'Parameters'),
        'matlab/Parameters',
    ]
    for c in cands:
        c = os.path.normpath(c)
        if os.path.isfile(os.path.join(c, 'Depth.mat')):
            return c
    raise FileNotFoundError(
        '找不到 Parameters 目录（需包含 Depth.mat 等）。请用 --params 指定，'
        '或设置环境变量 MAKE3D_PARAMS。')
