# Make3D

**Make3D: Learning 3D Scene Structure from a Single Still Image**
Ashutosh Saxena, Min Sun, Andrew Y. Ng — *IEEE TPAMI, vol. 30, no. 5, 2009*

从**单张 2D 照片**推断场景深度、生成 3D 模型的经典方法（2005–2008）。本仓库包含：

1. **官方源码**（MATLAB + C++ mex），已做 **Windows + 新版 MATLAB 适配**（R2024a + VS2022 实测跑通）；
2. **全新的 Python 复现**（numpy/scipy/scikit-image），复用官方学习参数，**无需 MATLAB**；
3. **浏览器 3D 查看器**（离线、无需插件）。

> 官方原始发布页：http://make3d.cs.cornell.edu/code.html
> 代码许可：CC BY-NC 3.0，**仅限非商业使用**。

---

## 目录结构

```
Make3D/
├── Make3D_paper.pdf      论文原文
├── Assets/               示例图片（pic1/2/3.png）
├── matlab/
│   ├── Codes/            官方 MATLAB 源码（LearningCode + third_party + …）
│   └── Parameters/       官方学习参数（18 个 .mat，推理必需）
├── python/               Python 复现（无需 MATLAB）
│   ├── make3d.py         主入口
│   ├── make3d/           实现包（filters / features / predict / mesh …）
│   └── requirements.txt
└── docs/
    └── image3dstiching_analysis.md   官方多图拼接版本的分析与 bug 清单
```

---

## 一、Python 版（推荐，无需 MATLAB）

### 环境

```bash
cd python
pip install -r requirements.txt     # numpy scipy scikit-image pillow matplotlib
```

### 运行

```bash
python make3d.py ../Assets/pic1.png -o output
# 可选参数：
#   --params <目录>   指定 Parameters 目录（默认自动找 ../matlab/Parameters）
#   --no-mesh         跳过 3D 网格输出
#   --no-viz          跳过可视化输出
```

单张图约 1–3 分钟（最耗时的 17 通道滤波器组是在官方训练分辨率 2272×1704 上计算的）。

### 输出（`-o` 目录，默认图片同目录）

| 文件 | 内容 |
|---|---|
| `<名>_depth.npy` | 55×305 深度图（米） |
| `<名>_depth.png` | 深度可视化（放大到原图尺寸，turbo 色图） |
| `<名>_mesh.wrl` | **3D 模型**（VRML2，与官方格式一致） |
| `<名>_mesh.ply` | 3D 模型（PLY，MeshLab/CloudCompare 可开） |
| `<名>_mesh.jpg` | 贴图（原图拷贝） |
| `<名>_sup.png` | 超像素分割可视化 |

### 查看 3D 模型

```bash
python ../matlab/Codes/LearningCode/watch3D.py output/<名>_mesh.wrl
```

（`watch3D.py` 会把模型 + 贴图打包成自包含 HTML 并用浏览器打开；也可用 [3dviewer.net](https://3dviewer.net) 打开 `.wrl`。）

### 多图重建（按官方 image3dstiching 源码思路实现）

```bash
# 把有重叠的照片放进 python/input/（默认输入目录，按文件名排序成链）
python multi3d.py input -o output/多图
# 或不带参数（默认读 python/input/）
python multi3d.py
```

实现结构（每一步对应官方源码函数，详见 `docs/image3dstiching_analysis.md`）：

| 官方环节 | 本实现 |
|---|---|
| 单图深度（OneShot3dEfficient） | 同单图版管线（无 MRF，见上文差异说明） |
| SURF 匹配 + 互惠筛选（readSurf/symmatch） | SIFT + 双向 Lowe 比值 + 互惠（官方 SURF 依赖 32 位 Linux 二进制） |
| 8 点法 F + RANSAC → E → 位姿（GeneralRansac/getFnpt/EstPose） | findFundamentalMat(FM_8POINT+RANSAC) + recoverPose |
| **深度约束搜索**（CalMatchSearchRegin） | 用预测深度区间把极线压缩成短线段，剔除区间外匹配后重估位姿 |
| 两视图 BA 迭代剔点（SparseBAWraper） | 三角化 + 重投影误差剔点 + solvePnP 位姿精化（简化版 BA） |
| 尺度桥（UniformDepthScale） | 匹配点处预测深度的稳健尺度拟合（中位数 + MAD 剔点 + 最小二乘） |
| 链式位姿复合 + VRML Inline 元模型（PairReInferenceSepRender/BuildVrmlMetaModel） | 同一复合公式，输出 `scene.wrl` 元模型 |

输出：

| 文件 | 内容 |
|---|---|
| `combined.ply` | 合并的**彩色点云**（MeshLab/CloudCompare 可开） |
| `scene.wrl` | 顶层 VRML 元模型（Transform + Inline，对应官方结构） |
| `<名>_mesh.wrl` | 每张图各自的 3D 网格 |

> 注意：与官方一致，本实现是**增量链式拼接**（无全局 BA），误差沿链累积；相邻图
> 匹配失败（重叠不足）时会警告并作为独立视图保留。纯平移的退化位形下相对旋转有歧义，
> 建议拍摄时带一点相机旋转。

### 实现说明（与 MATLAB 版逐模块对齐）

| MATLAB | Python | 说明 |
|---|---|---|
| `gen_Sup_efficient` + `segmentImgOpt` mex | `make3d/features.py:gen_sups` | 3 尺度 Felzenszwalb 图割（skimage 同算法），小超像素合并 + 邻接表（`premerge`） |
| `calculateFilterBanks_old` | `make3d/filters.py` | 17 通道滤波组（9 Laws + 2 色度 + 6 Navatia-Babu），conv2 'valid' + 边缘复制 + 绝对值 |
| `GenTextureFeature_InnerMulSup` | `make3d/features.py:texture_features` | 3 尺度 × H2/H4 共 102 维纹理特征（scale-1 用主导超像素掩码窗口均值，与原 mex 一致）+ 地面特征 + 超像素列 |
| `f_sup_old` | `make3d/features.py:shape_features` | 13 维形状特征（保留官方"SFeaMax 复用第 5 个"的怪癖） |
| `gen_predicted` | `make3d/predict.py:predict_depth_var` | log 空间线性回归 `depth=exp(w·[1;fea])`，权重按图像行分组（525×55） |
| `gen_predicted_GS_efficient` | `make3d/predict.py:predict_ground_sky` | 逐行逻辑回归（11 个批次权重文件） |
| `GenerateRay` / `im_cr2w_cr` | `make3d/mesh.py` | 相机光线、3D 位置、纹理坐标 |
| `WrlFacestHroiReduce` mex | `make3d/mesh.py:build_mesh` | 边界顶点 + 三角面 + WRL/PLY 输出 |

**与 MATLAB 版的两点差异（有意简化）**：

1. **不含平面参数 MRF**（`ReportPlaneParaMRF_Conditioned` 的 L1 优化）与 `SupRayAlign` 直线对齐——Python 版直接输出每超像素回归深度（即论文中"无 MRF 基线"），深度图呈超像素块状属预期现象。
2. 官方默认 `SkyThreshold=1` 使天空掩码恒为 False（sigmoid 恒 <1），`CleanedSupNew` 因此为空操作——Python 版忠实保留了这一行为。

**正确性验证**：`validate/` 目录内是与 MATLAB 版逐模块对比的脚本（滤波器组、窗口均值 mex、特征向量、深度图）。在示例图 pic1.png 上，Python 与 MATLAB 的
`Predicted.depthMap` 对比：**相关系数 0.99995，中位相对误差 0.12%**（残余差异来自 Felzenszwalb 标签编号顺序与插值舍入，不影响精度）。

---

## 二、MATLAB 版（官方源码，Windows 适配）

### 环境

- MATLAB（R2017a+，本仓库在 R2024a 验证）
- C++ 编译器（MSVC 或 MinGW-w64）

### 运行

```matlab
cd <仓库根>/matlab/Codes/LearningCode
mex -setup cpp                 % 首次
InitialPath(true)              % 编译 4 个 mex 并加载路径（改过 .cpp 后重跑）
OneShot3dEfficient('./test.jpg', './')
```

单张图约 80 秒，依次打印 `Creating Superpixels → Creating Features → Starting Inference → Writing WRL → Done`。

输出（当前目录，文件名 = 图片名 + `_`）：

| 文件 | 内容 |
|---|---|
| `test_.wrl` | **3D 模型**（VRML2） |
| `test_.mat` | 深度图 |
| `test_.ppm` | 超像素分割可视化 |
| `test_.jpg` | 原图拷贝（供贴图） |

> ⚠️ 第二个参数是**输出目录**，必须以 `/` 结尾且**事先存在**（代码是字符串拼接）。
> 路径已全部相对化：`ParaFolder='../../Parameters/'`、`ScratchFolder='./scratch'`
> （从 `matlab/Codes/LearningCode` 出发解析到 `matlab/Parameters`）。

### Windows 适配修改清单（相对官方）

| 文件 | 修改 |
|---|---|
| `LearningCode/InitialPath.m` | `system('mkdir')` → 跨平台 `mkdir` |
| `third_party/.../segment-image-opt.h` | `random()` → `rand()` |
| `LearningCode/Inference/SupRayAlign.cpp` | `int DIM[3]` → `mwSize DIM[3]`；直线对齐加越界裁剪（修复 R2024a 崩溃） |
| `LearningCode/Inference/ReportPlaneParaMRF_Conditioned.m` | 移除 `gzip` 步骤（Windows 无 gzip） |
| `LearningCode/Debug/OneShot3dEfficient.m` | 默认路径相对化 |

---

## 三、官方多图拼接版本（image3dstiching）

官方包还带一个"多张图拼成大场景"的版本（论文 [2]）。它**不是全局 SfM**，而是
「成对增量链式拼接」：SURF 匹配 → 双视点位姿/BA → 用单目深度做尺度桥
（UniformDepthScale）→ 逐对复合位姿 → VRML `Inline` 拼进同一世界系。

该代码（2007 年）作为算法参考价值高，但**在现代环境无法直接运行**：入口参数个数
不符、10+ 处未定义变量、1 处语法错误、7 个缺失函数、SURF/SBA/SeDuMi 二进制缺失、
60+ 处 Unix 命令。完整分析与 235 条 bug 清单（含修复优先级）见
**[docs/image3dstiching_analysis.md](docs/image3dstiching_analysis.md)**。

---

## 四、运行结果展示

选择一张景观图：

<img src="matlab/Codes/LearningCode/图片集/test1.jpg" width=300></img>

过分割该图得到的超像素平面可视化：

<img src="Assets/pic3.png" width=300></img>

3D 视角效果如图：

<div style="display:flex;gap:16px;">
  <img src="Assets/pic1.png" alt="图1" style="width:350px;">
  <img src="Assets/pic2.png" alt="图2" style="width:350px;">
</div>

---

## 五、引用

使用本代码请引用（详见代码头部声明）：

1. *Learning Depth from Single Monocular Images* — Saxena, Chung, Ng, **NIPS 2005**
2. *3-D Depth Reconstruction from a Single Still Image* — Saxena, Chung, Ng, **IJCV 2007**
3. *Make3D: Learning 3D Scene Structure from a Single Still Image* — Saxena, Sun, Ng, **TPAMI 2009**

## 六、许可

代码遵循 **Creative Commons BY-NC 3.0**（非商业使用）。第三方库遵循各自许可。
