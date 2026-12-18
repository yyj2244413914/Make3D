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
├── watch3D.py            浏览器 3D 模型查看器（支持单图 .wrl 与多图元模型）
├── matlab/
│   ├── Codes/            官方 MATLAB 源码（LearningCode + image3dstiching + third_party）
│   └── Parameters/       官方学习参数（18 个 .mat，推理必需）
├── python/               Python 复现（无需 MATLAB，含完整 MRF 与多图重建）
│   ├── make3d.py         单图重建入口（完整平面参数 MRF）
│   ├── multi3d.py        多图重建入口（匹配 / BA / 尺度 / 遮挡精化 / MRF 再推理）
│   ├── make3d/           实现包（filters / features / predict / mrf / solver / multiview / mesh）
│   └── requirements.txt
└── docs/
    └── image3dstiching_analysis.md   官方多图拼接版本的分析与修复记录
```

---

## 一、Python 版（推荐，无需 MATLAB）

### 环境

```bash
cd python
pip install -r requirements.txt     # numpy scipy scikit-image pillow matplotlib opencv-python
```

### 单图重建（完整平面参数 MRF）

```bash
python make3d.py input/test1.jpg -o output
# 可选参数：
#   --params <目录>   指定 Parameters 目录（默认自动找 ../matlab/Parameters）
#   --no-mrf          跳过平面参数 MRF（仅输出学习深度基线）
#   --no-mesh         跳过 3D 网格输出
#   --no-viz          跳过可视化输出
```

Python 单图版已完整复现官方 **TextSup 子分割 + LoG 直线检测 + SupRayAlign 光线缝合 + 两轮 `SigmoidLogBarrierSolver` 平面参数 MRF**，与 MATLAB `FitDepth` 精度对齐。

### 输出（`-o` 目录，默认图片同目录）

| 文件 | 内容 |
|---|---|
| `<名>_depth.npy` | 55×305 最终深度图（FitDepth，米） |
| `<名>_depth_pred.npy` | 55×305 回归初值深度（MRF 前） |
| `<名>_depth.png` | 深度可视化（放大到原图尺寸，turbo 色图） |
| `<名>_mesh.wrl` | **3D 模型**（VRML2，与官方格式一致） |
| `<名>_mesh.ply` | 3D 模型（PLY，MeshLab/CloudCompare 可开） |
| `<名>_mesh.jpg` | 贴图（原图拷贝） |
| `<名>_sup.png` | 超像素分割可视化 |

### 查看 3D 模型

```bash
python watch3D.py output/<名>_mesh.wrl        # 仓库根目录下的浏览器查看器（离线）
python watch3D.py output/multi_py/scene.wrl   # 查看多图场景（同样支持 MATLAB Multi_*.wrl）
```

（`watch3D.py` 会把模型 + 贴图打包成自包含 HTML 并用浏览器打开；也可用 [3dviewer.net](https://3dviewer.net) 打开 `.wrl`。）

### 多图重建（对齐 Windows 移植版 `image3dstiching` 完整管线）

```bash
# 指定重叠视图列表，或传入图片目录（支持 --pairs "test1:test2,test2:test3" 手动配对）
python multi3d.py input/test1.jpg input/test2.jpg input/test3.jpg -o output/multi_py
# 或读取整个文件夹（自动检测连通生成树，自动跳过无关孤立图像）
python multi3d.py input -o output/multi_py
```

实现结构（完整对应 `matlab/Codes/image3dstiching`）：

| 官方环节 | 本实现（`make3d/multiview.py` & `multi3d.py`） |
|---|---|
| 单图深度与 MRF（`OneShot3dEfficient`） | 完整 `infer_single_view`（含 2 轮平面参数 MRF） |
| 特征匹配（`readSurf` / `symmatchRConS_thre`） | SIFT + 双向 Lowe 比值 + 互惠筛选 + 去重 |
| 鲁棒几何（`EnsembleRansac` / `getFnpt` / `EstPose`） | USAC_MAGSAC/RANSAC + rank-2 soft-L1 Sampson 精化 + E 4 位姿判别 |
| 稀疏 Bundle Adjustment（`SparseBAWraper` / `sba`） | `scipy.optimize.least_squares` 稀疏 Jacobian LM 优化（支持横竖屏混合 `K1/K2`） + 迭代剔点 |
| 深度约束与稠密匹配（`CalMatchSearchRegin` / `DenseMatch`） | 单目深度区间投影线段筛选 + 极线局部 NCC 稠密匹配补充 |
| 尺度桥与地面高度（`UniformDepthScale` / `CalGroundLevel`） | 精确 1D 加权 L1 中位数求解 `s1, s2` 与地面高度估计 |
| 射线遮挡检测与精化（`FindOccluPair` / `CorrolationMatch`） | 屏幕空间包围盒加速 Möller-Trumbore 遮挡检测 + 遮挡区 NCC 极线补全 |
| 多视角 MRF 再推理（`PlaneParaMRFTriangulateOneShot`） | `run_complete_mrf(..., tri_rays, tri_depths, tri_sups)`（`PosiTriM` + logistic 权重） |
| 链式位姿复合与元模型（`PairReInferenceSepRender` / `BuildVrmlMetaModel`） | `NegI` 坐标系严格复合，导出 `scene.wrl` + `combined.ply` + `reconstruction_info.json` |

输出：

| 文件 | 内容 |
|---|---|
| `combined.ply` | 合并的**彩色三角网格/点云**（MeshLab/CloudCompare 可开） |
| `scene.wrl` | 顶层 VRML 元模型（`Transform` + `Inline`，`watch3D.py` 可直接预览） |
| `<名>_mesh.wrl` / `.ply` / `.jpg` | 各视角缩放后的 3D 网格与贴图 |
| `reconstruction_info.json` | 各视角世界位姿 `R`、`T`、尺度与 `FitDepth` 统计 |

### 实现说明（与 MATLAB 版逐模块对齐）

| MATLAB | Python | 说明 |
|---|---|---|
| `gen_Sup_efficient` + `segmentImgOpt` mex | `make3d/features.py:gen_sups` | 3 尺度 Felzenszwalb 图割（skimage 同算法），小超像素合并 + 邻接表（`premerge`） |
| `calculateFilterBanks_old` | `make3d/filters.py` | 17 通道滤波组（9 Laws + 2 色度 + 6 Navatia-Babu），conv2 `'valid'` + 边缘复制 + 绝对值 |
| `GenTextureFeature_InnerMulSup` | `make3d/features.py:texture_features` | 3 尺度 × H2/H4 共 102 维纹理特征 + TextSup + 地面特征 |
| `f_sup_old` | `make3d/features.py:shape_features` | 13 维形状特征 |
| `gen_predicted` / `gen_predicted_GS_efficient` | `make3d/predict.py` | 逐行 log 线性回归（深度/方差）+ 地面/天空逻辑回归 |
| `ReportPlaneParaMRF_Conditioned` + `SigmoidLogBarrierSolver` | `make3d/mrf.py` & `make3d/solver.py` | 直线段对齐 + 2 轮稀疏牛顿 log-barrier L1 优化（支持多视角 `PosiTriM`） |
| `GenerateRay` / `im_cr2w_cr` / `WrlFacestHroiReduce` | `make3d/mesh.py` | 相机光线、边界顶点 + 三角面 + WRL/PLY 输出 |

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

## 三、MATLAB 多图拼接版（`image3dstiching`，已移植至 Windows）

官方包中的"多图拼接重建"模块（论文 [2]）原先依赖 2007 年 Linux 32 位二进制（SURF、SBA、SeDuMi）和大量 Unix shell 调用。本仓库已完成 **Windows + MATLAB R2024a 全链路移植与端到端跑通**：

### 运行

```matlab
% 直接运行试跑脚本（默认使用 Data/mytest 或从 python/input 拷贝 test1~test3.jpg）
run('<仓库根>/matlab/Codes/image3dstiching/try_multi.m')
```

或在命令行执行：

```powershell
D:\MatLab\bin\matlab.exe -batch "run('e:\一些论文\Make3D\matlab\Codes\image3dstiching\try_multi.m')"
```

### Windows `image3dstiching` 核心改造清单

| 模块 / 文件 | 改造内容 |
|---|---|
| `SURF-V1.0.8/*.exe` + `surf/GenerateSurfFeatures.m` | 修复 C++ 源码越界读与栈溢出并静态编译 Win64 匹配器（`symmatchRConS_thre.exe`、`OcluMatchRConS_thre.exe` 等），用 MATLAB `detectSURFFeatures`/`extractFeatures` 生成 128 维 Upright SURF 特征 |
| `sba-1.3/demo/eucsbademo.exe` + `SparseBAWraper.m` | 按 `_WIN64` ILP64 ABI 适配 MATLAB `libmwlapack`/`libmwblas` 并静态编译；`SparseBAWraper` 增加跨内参/横竖屏混合视图（`K2 -> K1`）虚拟像素归一化 |
| `LearningCode/Inference/SigmoidLogBarrierSolver.m` & `PlaneParaMRFTriangulateOneShot.m` | 用原生 `linprog` 可行起点 + 稀疏牛顿 log-barrier + `MAX_OUTER_ITER=30` + Hessian 正则化替代 YALMIP/SeDuMi |
| `useful/{UniformDepthScale.m, ScaleIntrinsicsForImage.m, TriangulateDepth.m, SolveOccluPoint.m}` | 加权 1D L1 中位数尺度求解、横竖屏自适应内参缩放、向量化 Möller-Trumbore 射线求交，以及修复 MATLAB 内置函数命名冲突（`kovesi_ransac.m` / `TriangulateDepth.m`） |
| `Occlu/{FindOccluPoint.m, CorrolationMatch.m}` | 过滤无效/天空深度、预分配并均匀子采样候选射线，消除多图再推理塌缩与长时间卡死 |

更多历史问题分析可参阅 **[docs/image3dstiching_analysis.md](docs/image3dstiching_analysis.md)**。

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
