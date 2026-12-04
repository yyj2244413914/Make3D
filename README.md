# Make3D

**Make3D: Learning 3D Scene Structure from a Single Still Image**
Ashutosh Saxena, Min Sun, Andrew Y. Ng — *IEEE TPAMI, vol. 30, no. 5, 2009*

从**单张 2D 照片**推断场景深度、生成 3D 模型的经典方法（2005–2008）。本仓库是官方源码（MATLAB + C++ mex），并做了 **Windows + 新版 MATLAB 适配**，实测在 **MATLAB R2024a + Visual Studio 2022** 上跑通。

> 官方原始发布页：http://make3d.cs.cornell.edu/code.html
> 代码许可：CC BY-NC 3.0，**仅限非商业使用**。

---

## 一、运行步骤（Windows）

### 环境准备

1. 安装 **MATLAB**（R2017a 及以上，本仓库在 R2024a 验证）；
2. 安装 **C++ 编译器**：MSVC（Visual Studio）或 MinGW-w64（MATLAB「附加功能」里搜索 `MinGW-w64 Compiler` 一键安装）。

### 编译与推理

```matlab
% 1) 进入主代码目录（必须 cd 到这里，代码里的相对路径依赖它）
cd <仓库根目录>/Codes/LearningCode

% 2) 配置 C++ 编译器（仅首次）
mex -setup cpp

% 3) 编译 4 个 mex 文件，并加载所有依赖路径
InitialPath(true)

% 4) 放一张“室外场景” jpg 到 LearningCode（例如 test.jpg），然后运行：
OneShot3dEfficient('./test.jpg', './')
```

单张图约 80 秒，会依次打印 `Creating Superpixels → Creating Features → Starting Inference → Writing WRL → Done`。

### 输出文件（当前目录，文件名 = 图片名 + `_`）

| 文件 | 内容 |
|---|---|
| `test_.wrl` | **3D 模型**（VRML2 格式） |
| `test_.mat` | 深度图（`MedSup` 等中间数据） |
| `test_.ppm` | 超像素分割可视化 |
| `test_.jpg` | 原图拷贝（供 WRL 贴图引用） |

> ⚠️ 第二个参数是**输出目录**，必须以 `/` 结尾（代码是字符串拼接，缺斜杠会拼错文件名）。例如 `'./'`、`'./out/'`。输出目录需**事先存在**。

### 查看 3D 模型

```bash
python watch3D.py test_.wrl
```

生成 `test_.viewer.html` 并自动用浏览器打开（离线可用：左键旋转 / 滚轮缩放 / 右键平移，自动贴照片纹理）。也可用 [3dviewer.net](https://3dviewer.net) 或 MeshLab 打开 `.wrl`。

---

## 二、目录总览

```
Make3D/
├── Make3D_paper.pdf        论文原文
├── README.md               本文件
├── .gitignore
├── Parameters/             推理所需的学习参数（18 个 .mat，约 1.3 MB）
└── Codes/
    ├── LearningCode/       主推理代码（MATLAB + mex）
    ├── third_party/        第三方依赖库
    ├── LaserDataCollection/  激光雷达数据采集/处理（训练管线用）
    ├── image3dstiching/    多张图拼接成大场景的版本（论文 [2]）
    ├── license.* / add-license.rb / Panaroma.sh / qsub*.sh   原版权与批处理脚本
    └── README              原始说明
```

---

## 三、每个文件夹 / 文件的功能

### 1. 顶层

| 项 | 功能 |
|---|---|
| `Make3D_paper.pdf` | 论文原文（TPAMI 2009） |
| `Parameters/` | 预训练参数，推理必需（见下文第 4 节） |
| `Codes/` | 全部源码 |
| `.gitignore` | 忽略 mex 编译产物、Python 缓存、输出文件等 |
| `README.md` | 本文件 |

### 2. `Codes/` 顶层

| 项 | 功能 |
|---|---|
| `LearningCode/` | **主推理代码**（核心） |
| `third_party/` | 第三方库（分割、优化、特征、SURF 等，见第 5 节） |
| `LaserDataCollection/` | 激光雷达深度数据的采集与预处理（`makeDepthImages*.m` 等），用于训练数据管线，推理不需要 |
| `image3dstiching/` | 多张图拼接/大规模场景重建版本（SURF 匹配 + 束调整），论文 [2] 使用 |
| `license.m/.cpp/.sh`、`add-license.rb` | 原版权声明文件，及给源码加 license 头的脚本 |
| `Panaroma.sh`、`qsubLoop*.sh` | 原始 Stanford 集群（PBS）批处理脚本，现无用处 |
| `README` | 原始说明文件 |

### 3. `Codes/LearningCode/` 内部

#### 3.1 顶层文件

| 文件 | 功能 |
|---|---|
| `InitialPath.m` | **运行前必执行**：编译 4 个 mex + `addpath` 加载所有依赖目录。`InitialPath(true)` 编译，`InitialPath(false)` 只加载路径 |
| `OneShot3dEfficient.m`（在 `Debug/`） | **单图推理主入口**：超像素分割 → 特征 → 深度/方差预测 → 平面 MRF → 输出 WRL |
| `SetupDefault.m` / `SetupDefault_New.m` / `SetupDefault_skiny.m` | 默认参数（图像分辨率 2272×1704、深度网格 55×305、相机内参、分割参数等）。当前代码用 `SetupDefault_New` |
| `Gen1StepInferenceData.m` | 生成单步推理所需的中间数据 |
| `Loop.m` / `LoopOneShot3dEfficient.m` | 对多张图片批量跑推理 |
| `initialize.sh` | 原始 Linux 初始化脚本（Windows 不用） |
| `watch3D.py` | 浏览器 3D 查看器（把 `.wrl` 打包成自包含 HTML） |
| `README` | 原始说明 |

#### 3.2 子文件夹

| 文件夹 | 功能 | 关键文件 |
|---|---|---|
| `Camera/` | 相机模型与光线几何 | `GenerateRay.m`（生成光线）、`im_cr2w_cr.m`（图像↔相机/世界坐标变换） |
| `DataProcess/` | 深度数据处理与评测 | `Depth_error*.m`（误差计算）、`gen_DepthGrid.m`/`gen_position3dgrid.m`/`PositionGrid.m`（深度网格化）、`extractData.m`、`LaserOccluLabel.m` |
| `Debug/` | 主入口与测试脚本 | `OneShot3dEfficient.m`（**主入口**）、`OneShotTest.m`、`OneShotBatchRecon.m`、`BatchReconstruct.m`、`TestSupStitch.m`、`RenderRelations.m`；`COneShot3dEfficient.cpp`（C++ 版，未使用）；`OldVersion/` 历史版本 |
| `EdgeLearning/` | 边缘学习 + 官方示例数据 | 含一组官方示例输入/输出（`outfolderimg-op36-p-251t000_*`）用于演示 |
| `Features/` | 特征提取 | `gen_Sup_efficient.m`（超像素分割）、`GenTextureFeature_InnerMulSup.m`（纹理特征/滤波器组）、`f_sup_old.m`（超像素形状特征）、`CleanedSupNew.m`、`makeSubSupMaskNew2.m`（多尺度）；`SparseAverageSample2DOptimized.cpp`（mex）；`OldBatchVersion/` |
| `Inference/` | MRF 推断（核心） | `RunCompleteMRF_efficient.m`（推断主流程）、`ReportPlaneParaMRF_Conditioned.m`（平面参数 MRF + 写 WRL）、`edgeSegDetection.m`（长直线检测）、`MultiScalAnalyze.m`（多尺度遮挡）、`SupRayAlign.cpp`（直线对齐 mex）、优化器（`SigmoidLogBarrierSolver.m`、`Min_minimizer.m`、`NativeSigmoidLogBarrierSolver.cpp`）；`OldVersion/`、`ResearchTrials/` |
| `Learning/` | 学习/训练相关（官方未发布完整训练，仅含预测/学习函数） | `gen_predicted.m`（深度/方差预测）、`gen_predicted_GS_efficient.m`（地面/天空预测）、`Learn.m`/`LearnDepth.m`/`LearnVariance.m`；`OldBatchVersion/` |
| `ObjectDetection/` | 行人检测 + 结合检测的单图重建 | `LoopPerson.m`、`ReInfGivenPersonDetection.m`、`RefineBox.m`、`PlotBox.m` |
| `Rendering/` | WRL(VRML) 输出 | `WrlFacestHroiReduce.cpp`（mex，把深度网格写成 `.wrl`）；`Oldversion/` |
| `Unknow/` | 杂项工具（官方拼写如此） | `BHash2BMap.m`、`LaserDetectOcc2Bp.m`、`PlotGridBoundary.m`、`removeOffsetPointsReplaceDepth.m` |
| `Useful/` | 通用工具 | `ImgCo2Matrix.m`/`Matrix2ImgCo.m`（坐标变换）、`DisplaySup.m`/`displayDepthMaps.m`（可视化）、`RayImPosition.m`、`norms.m`；`OldVersion/` |
| `UserInterface/` | UI 辅助 | `class_map.m`（类别标签着色） |
| `viewer/` | `watch3D.py` 依赖的本地 three.js | `three.min.js`、`OrbitControls.js` |
| `图片集/` | 示例输入图片 | `test1.jpg`、`test2.jpg` |

### 4. `Parameters/`（推理必需，缺失会报错）

| 文件 | 功能 | 被加载于 |
|---|---|---|
| `Depth.mat` | 深度回归权重（超像素 → 深度） | `Learning/gen_predicted.m` |
| `Var.mat` | 深度方差回归权重 | `Learning/gen_predicted.m` |
| `Ground.mat` | 地面回归权重 | `Learning/gen_predicted.m` |
| `Sky.mat` | 天空回归权重 | `Learning/gen_predicted.m` |
| `FeaMax.mat` | 纹理特征归一化（最大值） | `Features/GenTextureFeature_InnerMulSup.m` |
| `SFeaMax.mat` | 形状特征归一化（最大值） | `Features/f_sup_old.m` |
| `GrndSkyTheta_Train400_WeiBatNu1..11.mat` | 地面/天空分类器（11 个训练批次的权重） | `Learning/gen_predicted_GS_efficient.m` |

> 注意：官方参数包里还有一个 `Old/` 子目录（约 152 MB 的旧版训练权重 `Depth_Train400_*`/`Var_Train400_*`），**当前推理不使用**，本仓库已移除。如需复现训练，重新下载官方 `MakedLearnedParameters_v0.1.tar.gz` 即可。

### 5. `third_party/` 主要第三方库

| 库 | 用途 |
|---|---|
| `Superpixels/` | Felzenszwalb 图割超像素分割（`segmentImgOpt.cpp` mex 的来源） |
| `opt/` | 优化器：`yalmip`（建模语言）、`SeDuMi_1_1R3`（半定规划求解）、`lmirank` |
| `EdgeLinkLineSegFit/` | 边缘连接与直线拟合 |
| `ffw/` | Fast Filter Wrapper：快速滤波器组（纹理特征） |
| `kovesi/` | Peter Kovesi 的计算机视觉工具（相位一致性等） |
| `lightspeed/` | Tom Minka 的 MATLAB 工具库 |
| `PhotoPopUp/` | Hoiem 的照片弹起（单图重建） |
| `qtfm/` | 四元数工具箱 |
| `Rectification/` | 图像校正 |
| `sba-1.3/` | 稀疏束调整（Sparse Bundle Adjustment） |
| `SURF-V1.0.8/`、`SURF-V1.0.8_Original/` | SURF 特征 |
| `torr/`、`zisserman/`、`vlutil/` | 多视图几何 / 视觉工具 |
| `vrippack-0.31/` | Stanford VRIP：体素深度图 → 网格（训练数据管线用） |
| `ann_1.1.1/` | ANN 近似最近邻 |
| `3dRecon/` | 3D 重建工具 |
| `BlueCCal/` | 相机标定 |
| `local_ext_mod/`、`missing-data/` | 局部极值、缺失数据处理 |

---

## 四、运行结果展示

选择一张景观图：

<img src="Codes/LearningCode/图片集/test1.jpg" width=300></img>

过分割该图得到的超像素平面可视化：

<img src="Assets/pic3.png" width=300></img>

3D视角效果如图：
<div style="display:flex;gap:16px;">
  <img src="Assets/pic1.png" alt="图1" style="width:350px;">
  <img src="Assets/pic2.png" alt="图2" style="width:350px;">
</div>


## 五、相对官方版的修改（Windows / 新版 MATLAB 适配）

| 文件 | 修改 |
|---|---|
| `LearningCode/InitialPath.m` | `system('mkdir ./bin/')` → 跨平台 `mkdir('bin')` |
| `third_party/Superpixels/.../segment-image-opt.h` | `random()` → `rand()`（POSIX 函数在 MSVC 不存在） |
| `LearningCode/Inference/SupRayAlign.cpp` | `int DIM[3]` → `mwSize DIM[3]`（R2018a+ API）；并给直线对齐加**越界裁剪**（修复 R2024a 段错误崩溃） |
| `LearningCode/Inference/ReportPlaneParaMRF_Conditioned.m` | 移除 `gzip` 步骤（Windows 无 gzip，会把 wrl 清成 0 字节） |
| `LearningCode/Debug/OneShot3dEfficient.m` | 参数/临时目录改为**相对路径**（`./scratch`、`../../Parameters/`） |

---

## 六、引用

使用本代码请引用（详见代码头部声明）：

1. *Learning Depth from Single Monocular Images* — Saxena, Chung, Ng, **NIPS 2005**
2. *3-D Depth Reconstruction from a Single Still Image* — Saxena, Chung, Ng, **IJCV 2007**
3. *Make3D: Learning 3D Scene Structure from a Single Still Image* — Saxena, Sun, Ng, **TPAMI 2009**

## 七、许可

代码遵循 **Creative Commons Attribution-Noncommercial 3.0**（非商业使用）。第三方库遵循各自许可。详见 `Codes/` 下 license 文件。
