# Make3D 多图 3D 重建管线（`image3dstiching`）源码分析

> 分析对象：`E:\Make3D\matlab\Codes\image3dstiching\`（含 `LearningCode\` / `third_party\` 中被调用的部分）
> 代码年代：Saxena / Sun / Ng, Make3D, 约 2007 年，面向 **Linux + MATLAB R2007a**
> 目标：梳理「多张图片 → 一个 3D 场景（WRL）」的完整实现，并给出 bug 清单（Windows / 新 MATLAB 兼容 + 逻辑）
> 分析方式：只读静态阅读。所有结论均标注 `文件:行号`。

---

## 0. 摘要（TL;DR）

1. **它不是"多视图立体"或"全局 SfM"**。真正的机制是**成对（pairwise）增量链式拼接**：
   对每一对重叠图像做 *约束 SURF 匹配 → 本质矩阵 RANSAC → 8 点分解位姿 → 单目深度定标（解尺度）→ 两视图稀疏 BA*，
   然后把 Img2 的位姿用 `Img1 的全局位姿 ∘ 相对位姿` 复合出来，存进 `data/ModelStatus/*.mat`；
   最后每张图各自用自己的单目深度 + 平面参数 MRF **再推断**出网格，输出一个自己的 `.wrl`，
   再由 `BuildVrmlMetaModel` 生成一个 **只含 `Inline` + `Transform` 的顶层 meta-WRL** 把它们摆到同一世界坐标系里。
   **全流程没有一次多视图全局 BA**（`SparseBAWraper` 写 `cams` 文件时只写 2 个相机，见 `BundleAdjustment\SparseBAWraper.m:63-66`）。
2. **这份代码在当前这台 Windows 机器上基本不可能直接跑通**，原因分三层：
   - **外部可执行程序缺失/平台不符**：SURF 的 8 个 `.ln` 可执行文件全是 **Linux ELF32**；SBA 的 `eucsbademo` **没有二进制**（只有源码，且 `Makefile` 写死了 `/afs/...` 的 CLAPACK）；
   - **函数缺失**：`exifread`、`getFnpt`、`EnsembleRansac`、`fundistEnsmble`、`isdegenerate`、`plotmatches`、`normxcorr2_mex` 在整个仓库里**根本没有定义**；`third_party\fmatrix`、`third_party\normxc_cpp`、`third_party\sift`、`third_party\opt\SeDuMi_1_1R3` 这四个被 `addpath` 引用的目录**在磁盘上不存在**；
   - **Unix 依赖**：`system('ls ...')` 用于"判断文件是否存在"（60+ 处）、`cp`/`sed`/`gzip`/`mkdir`、`save /afs/...` 直接写死绝对路径。
3. **已有 4 个 x64 编译产物**：`LearningCode\bin\{segmentImgOpt, SparseAverageSample2DOptimized, SupRayAlign, WrlFacestHroiReduce}.mexw64`，即 `InitialPath.m` 需要编译的 4 个 mex **已经全部构建好了**（现代 MSVC / UCRT 工具链）。**其它地方没有任何 `.mexw64`**，只有 16 个 32 位 Linux `.mexglx`。
4. **逻辑 bug 里最要命的几个**（详见 §5）：
   - `Batch\Model.sh:177` 等 10 个脚本调用 `main(...)` 时传 **5 个参数**，而 `main.m:39` 只声明 **4 个** → `Too many input arguments`，入口直接死；
   - `FindOccluPair.m:175` 和 `:200` 有裸的 `save /afs/cs/group/.../OccluPointFind.mat`（调试残留），路径不存在 → 主遮挡检测一进入就报错；
   - **`Refinement\CorrMatchPointsGivenOcclusion.m:137-138`** 使用了 **5 个未定义的变量**（`Img1Index`/`Img2Index`/`PostFixStrAfter`/`Img1`/`Img2`，都不在形参表里）→ `MetricRecon.m:243` 的互相关精化分支**必崩**；
   - **`Refinement\RedundentPlanePick.m:50-51`** 写了 `A = B = expr` 的**链式赋值**，不是合法 MATLAB → 该文件根本无法解析（`OcclusionRemoveRefineMent.m:112` 调用它）；
   - `FlagSetup.m` 缺 9 个 `MetricRecon` 要用的字段（`Refinement` / `RefinementInference` / `FlagPreloadOccluDetectMatches` / ...），而 `FlagSetupTestPairNew.m` 才有 → 用 `FlagSetup` 必然 `Reference to non-existent field`；更糟的是 `addpath` 的**前插语义**让 `FlagSetup` 实际解析到 `LearningCode\ObjectDetection\FlagSetup.m`（只有 2 个无关字段）；
   - `FindOccluPair.m:72` 把 Img2 的深度乘了 `GlobalScale(1)`（应为 `GlobalScale(2)`）→ 第二张图的 3D 位置整体错误，遮挡判定失效；
   - `PoseMatchEst.m:76`、`:130`，`PairReInferenceSepRender.m:97`，`GenMatches.m:87`，`DenseMatch.m:50`，`MainProcess.m:202`：第二张图用了 **第一张图的深度图**（`ImgInfo(1)` / `Depth1`）—— 同一个复制粘贴错误出现了 **6 次**；
   - `TestVersion\MainProcess.m:175` 调用 `EstPose(E,x,...)`，但 `EstPose` 的签名是 `(defaultPara, E, x, ...)` → 参数整体错位一位；
   - `surf\surfFeature_thre.sh:72` 的二进制路径 `../third_party/...` **少一层 `../`**（同目录另两个脚本都是 `../../third_party/...`）→ SURF 根本没被调用过；
   - `match\DenseMatch.m:69` / `match\GenMatches.m:79` 拼的匹配文件名少了 `_<abs>_<ratio>` 后缀 → 永远读不到匹配结果。
5. **性能/内存**：`Refinement\CleanMatch.m:45,48` 与 `useful\AddMatch2Model.m:77` 都构造 **N×N（×2）** 的距离矩阵，N 上万时 ~1–2 GB，`useful\triangulation.m:49-52` 在循环里 `blkdiag` 是 O(N²)。

---

## 1. 代码布局（只列与多图重建相关的）

```
matlab/
├── Parameters/                      ← 学习好的模型参数（19 个 .mat）—— 已齐备
└── Codes/
    ├── image3dstiching/             ← 本报告主对象
    │   ├── main.m                   ★ 官方"多图"主入口（4 参数）
    │   ├── MetricRecon.m            ★ 单对图像的核心：位姿 → 再推断 → 遮挡精化
    │   ├── SingleModelInfo.m         单目深度：调用 LearningCode 或读已存 _NonMono.mat
    │   ├── SetupAllPerFolder.m       一次性 setup（Exif/GPS/IMU/SURF）
    │   ├── Stiching3dParameterSetup.m  ← 脚本（不是函数），组装 defaultPara
    │   ├── FlagSetup.m               ← 脚本，不完整的 flag 集（问题源）
    │   ├── FlagSetupTestPairNew.m    ← 脚本，真正在用的完整 flag 集
    │   ├── image3dstichingSetPath.m  ← 脚本，addpath
    │   ├── PosrEst/        PoseMatchEst.m, TestWholePostMatch.m
    │   ├── match/          CalMatchSearchRegin.m, GenMatches.m, readSurfMatches.m,
    │   │                   surfMatch*.sh, DenseMatch.m, TrackBuilding.m
    │   ├── surf/           MakeSureSurfDone.m, readSurf.m, surfFeature*.sh
    │   ├── ransac/         GeneralRansac.m, EstPose.m, ransacmatches.m
    │   ├── BundleAdjustment/ SparseBAWraper.m, readBA.m       （只有 2 个文件 = 只有两视图 BA）
    │   ├── Occlu/          FindOccluPair.m, FindOccluPoint.m, CorrolationMatch.m, FindTarget.m
    │   ├── Refinement/     CleanMatch.m, MatchPointsGivenOcclusion.m,
    │   │                   CorrMatchPointsGivenOcclusion.m, OcclusionRefinement.m
    │   ├── Inference/      PairReInferenceSepRender.m, SingleImgReInference.m,
    │   │                   ReInference.m, CalGroundLevel.m
    │   ├── useful/         50+ 小工具（AddMatch2Model / SaveModelSatus / triangulation /
    │   │                   UniformDepthScale / BuildVrmlMetaModel / Rotation2Q ...）
    │   ├── Batch/          ★ 实际驱动脚本（bash + qsub + matlab heredoc）
    │   ├── developmentTool/ 调试脚本（TestScript.m / TestChainScript.m 是最"当前"的用法样例）
    │   └── TestVersion/    ★ 另一套（更早/更实验）实现：MainProcess.m + MetricRecon_v1.m
    ├── LearningCode/       单目推断（OneShot3dEfficient / PlaneParaMRFTriangulateOneShot）
    │   └── bin/            ★ 4 个 .mexw64（已编译）
    └── third_party/        SURF-V1.0.8 / sba-1.3 / kovesi / vlutil / yalmip / Superpixels ...
```

**先分清两套"主入口"**，否则会看糊涂：

| 入口 | 文件 | 签名 | 状态 |
|---|---|---|---|
| **A. 官方多图入口** | `main.m:39` | `main(Fdir, PairList, Wrlname, defaultPara)` | **在用**（`Batch\*.sh`、`developmentTool\Test*Script.m` 都调它） |
| B. 旧两图 demo | `TestVersion\MainProcess.m:39` | `MainProcess(defaultPara, Fdir)` | 早期交互式脚本，交互 `input()` 选图，**不适用于多图** |
| C. 更早的巨型单函数 | `TestVersion\MetricRecon_v1.m:39` | `function [] = MetricRecon(defaultPara, ImgInfo, Fdir, left, right, Wrlname, appendOpt, RenderFlag)` | **文件名与函数名不一致**，且与 `MetricRecon.m` 重名 → 实际不可调用（死代码） |

> 用户任务里猜 `TestVersion\MainProcess.m` 是主入口 —— 实际上它是**旧的单对/交互版**。真正的多图管线是 `main.m` + `MetricRecon.m`。`MainProcess.m` 值得看是因为它把整条数学链路写在一个文件里（便于理解算法），但它有几个独有的、更严重的 bug（§5.B 的 B-18…B-22）。

---

## 2. 管线总览

### 2.1 顶层驱动：`Batch/*.sh`（bash + PBS/qsub + MATLAB heredoc）

真正"一键跑"的脚本是 `Batch\ChainListModel.sh` / `Batch\ChainListModelCorr.sh`（后者 = 多一个"互相关匹配"精化开关）。它做的事（`ChainListModelCorr.sh:39-116`）：

```
1  cd $PBS_O_WORKDIR
2  matlab -nojvm -nodisplay <<EOF
3      cd ..                                    ← 从 Batch/ 回到 image3dstiching/（所有相对路径的前提）
4      image3dstichingSetPath                   ← addpath 全家桶
5      Fdir = '/afs/.../TestMultipleImage/$Task' ← 数据集目录（写死 /afs）
6      读 ./Batch/$ChainList，每行是一个"链"：
            "IMG_0665 IMG_0668 IMG_0677 IMG_0675 IMG_0676"
7      把一行拆成相邻对 ChainList = { (1,2); (2,3); (3,4); ... }
        并拼出 Wrlname = Task_IMG_0665_IMG_0668_..._IMG_0676
8      FlagSetupTestPairNew                     ← 完整 flag 集
9      覆盖 Flag.FlagImgInfoLoadPreStorage=3 / PoseMatches=1 / ReInference=1 / Refinement=1 ...
10     Stiching3dParameterSetup                 ← 组装 defaultPara（此时才用到上一步的 Flag）
11     defaultPara.AbsThre=..., RatioThre=...
12     main( Fdir, ChainList, Wrlname, defaultPara )   ★ 核心循环
EOF
```

`PairListModel.sh` 是同一套，只是 `Flag.Refinement = 0`（不做遮挡精化）。
`Batch\Match.sh` / `Occlu*.sh` 是**只跑某一个阶段**的调试脚本（只做匹配 / 只做遮挡），不是完整管线。

> `developmentTool\TestScript.m` 和 `TestChainScript.m` 是**最干净的"手工复现"样例**（直接在 MATLAB 里跑，不走 bash），推荐作为阅读起点：`TestScript.m:79-102`、`TestChainScript.m:73-97`。

### 2.2 `main.m`：外层循环

```
main.m:39   function main(Fdir, PairList, Wrlname, defaultPara)
             │
   :52       defaultPara.Wrlname = [defaultPara.Wrlname '_' Wrlname]     ← 拼模型名，如 'Multi_Gates'
   :56-63    system('ls Fdir/data/ModelStatus/')  → 不存在则 system('mkdir ...')
             system('ls Fdir/info/')            → 不存在则 system('mkdir ...')
   :65-73    if Flag.NewModelList → ImgAddedList = {}（全新模型）
             else               → load data/ModelStatus/<Wrlname>.mat，从 ModelStatus 恢复已处理图列表（增量续跑）
   :77-107   预采集信息，四选一（Flag.FlagImgInfoLoadPreStorage = 0/1/2/3/else）
               0: ExifExtractDir → ExtractGPSInfo → ExtractRotationInfo（全自动，需 .ubx GPS 文件）
               1: Exif + 读 info/*.kml（Google Earth 人工修正）+ AllXWorld
               2: Exif + IMU + kml + AllXWorld
               3: 只有 Exif（★ 全自动批处理用的就是这个）
               else: 直接 load data/ImgInfo.mat（手工调好的）
   :112      MakeSureSurfDone(defaultPara, ImgInfo)   ← 逐图生成 .surf / .surfDense
   :118      while length(ImgAddedList) <= length(ImgInfo)
   :128-129      ImgA = PairList{i,1}; ImgB = PairList{i,2}（或交互 input）
   :136-138      if ReadImgCount == NuPair → defaultPara.LastImgFlag = 1（最后一张标记，用于渲染策略）
   :142-143      [ImgAIndex] = ImgInfoIndexFromName(ImgInfo, ImgA)  ← 名字 → 索引
   :147      ★ [defaultPara NewImgInfo fail] = MetricRecon(defaultPara, ImgInfo([A B]))
   :149-152      if fail > 0 → return（整条链终止，不跳过）
   :155-156      ImgInfo(A) = NewImgInfo(1); ImgInfo(B) = NewImgInfo(2)   ← 把更新后的模型写回全局
   :159-160      ImgAddedList{end+1} = ImgA / ImgB
   :165          defaultPara.Flag.FlagFirstPair = 0   ← 第一对之后，位姿从 ModelStatus 取而不是 [I 0]
             end
```

### 2.3 `MetricRecon.m`：单对图像 = 管线的"心脏"

`MetricRecon.m:39  function [defaultPara ImgInfo fail] = MetricRecon(defaultPara, ImgInfo)`

```
 66-67   I1/I2 = imreadbw(Fdir/pgm/<Img>.pgm)          ← 读灰度图（来自 sift/vlutil）
 75      ── 步骤 1：单目深度 ──────────────────────────────────────────────
         SingleModelInfo(defaultPara, ImgInfo)
           └─ 若 data/<Img>/<Wrl>_<Img>_NonMono.mat 存在 → load 其中的 model（已经过再推断的模型）
              否则 load <Img>__AInfnew.mat，或 cd ../LearningCode 跑 OneShot3dEfficient(...)
              然后 CleanUpMonoInfo2MultiInfo 整理成统一结构
 78-88   ── 步骤 2：鲁棒位姿 + 匹配（Flag.PoseMatches）──────────────────
         [Pair, ImgInfo, Matches, fail] = PoseMatchEst(defaultPara, ImgInfo)
         （细节见 2.3.1；成功则 Pair 含 R / T / lamda / DepthScale / Xim）
 93-101  ── 步骤 3：再推断 + 渲���（Flag.ReInference 或 缺 _NonMono.mat）──
         PairReInferenceSepRender(defaultPara, Pair, ImgInfo, Flag.FlagFirstPair)
         （细节见 2.3.2）
104-346 ── 步骤 4：成对遮挡检测 + 遮挡感知匹配（Flag.Refinement）──────
         118-137  FindOccluPair(..., SurfFlag=1)   → 每个 SURF 特征点被挡住的深度
         141-146  Mask = PointDepth./OccluDist > OcclusionRatioThre  (1.1)
         155-160  MatchPointsGivenOcclusion(...)   → SurfMatches（只在"看得见"的区间搜匹配）
         173-187  PriorPose = [R;R'] / [T;-R'T] → TestWholePostMatch → PairNew（合并 + RANSAC + BA）
         193-221  FindOccluPair(..., SurfFlag=0)   → 每个"射线采样点"级别的遮挡
         243-248  CorrMatchPointsGivenOcclusion(...) → CorrMatches（归一化互相关）
         253-258  CleanMatch ×2（正反两次一致性）去除冗余匹配
         264-279  triangulation → lamda1/lamda2（除以 GlobalScale 回到局部尺度）
                  → AddMatch2Model(Img1) / AddMatch2Model(Img2)  把三角化深度写成再推断的约束
         284-345  ── 步骤 5：用新位姿与新匹配再推断一次 ──
                  SingleImgReInference(Img1) → BuildVrmlMetaModel
                  SingleImgReInference(Img2) → BuildVrmlMetaModel
                  SaveModelSatus({Img1,Img2}, GroundLevel, R, T, Scale, FlagFirstPair)  ← 写全局位姿
```

#### 2.3.1 `PoseMatchEst.m` —— "怎么从两张图得到 R、T 和尺度"

这是最核心的算法函数（`PosrEst\PoseMatchEst.m:39`）：

```
 73-76   f1 = readSurf(Img1,Fdir,'Dense'); f2 = readSurf(Img2,...,'Dense')  ← 全部 SURF 特征（不是匹配）
 80      [MeasR MeasT] = InitPoseMeas(defaultPara, ImgInfo(1), ImgInfo(2))
           └─ 只用 GPS(.Geo) + IMU(.Rw) 估一个粗糙相对位姿（Build3DRotationM / World2LocalCoord）
              没有 GPS/IMU 就返回空 → 走"无先验"分支
 85      [Rc1,Rc2,ConS1,ConS2,ConSRough1,ConSRough2] = CalMatchSearchRegin(...)
           └─ ★ 用 R、T 和单目深度 D1/D2 给**每个特征点**算一个"目标图上的搜索框"
              深度搜索范围 = [D/MaxRatio, D*MaxRatio] ∩ [Closestdist, FarestDist]
              把 3D 点在该范围两端投影到另一相机 → 得到两点 → 旋转矩形（RConS = Rotation+Constrain Search）
 88-91   Vector2Ipoint(...) → 写成 Fdir/surf/RConS_<Img>.txt 和 RConSRough_<Img>.txt
 94-102  cd match; system('./surfMatchRConS.sh Fdir Img1 Img2 Dense absThre ratioThre')
           └─ bash → ../../third_party/SURF-V1.0.8/symmatchRConS_thre.ln  (C++ 对称匹配 + 搜索框)
              → Fdir/surf_matches/<Img1>-<Img2>.match_RConSDense_<abs>_<ratio>
 118-123 readSurfMatches(...,'_RConSDense_0.2_0.6',1,1) → f1,f2,matches(2×N，0-based +1)
 138     EnsembleRansac(...)  ← 用"集成 RANSAC"（多次采样统计 Sampson 距离）→ 每个匹配的置信度
 139     kurtosis(SampsonDist')  → 峰度作为分布先验
 142     [F0,inliers,...] = GeneralRansac(defaultPara,f1,f2,matches,D1,D2,kurtosis',8)
           └─ 真正 RANSAC：ransacfitfundmatrix（第三方 kovesi，被改造成带 defaultPara/Depth 的 11 参数版）
 159-162 MatchDensityWeights = CalMatchDensityWeights(...);  F = getFnpt(F0, x1', x2', w)
           └─ ★ 非线性最小二乘（Sampson 误差加权）精化 F —— **getFnpt 在本仓库中不存在**
 163     E = K2' * F * K1                          ← 本质矩阵
 165     EstPose(defaultPara, E, x_calib, [], MeasR(1:3,:))
           └─ SVD(E) → 4 组 (R,T) → 用"正深度比例 > 0.2"筛，多个候选用 prior R 的旋转轴距离挑
              同时做三角化得到 lamda1/lamda2（T 为单位长度时的视差深度）
 182     SparseBAWraper(...)  → 写 info/cams, pts, calib → 调 ../third_party/sba-1.3/demo/eucsbademo
           └─ 两视图稀疏 Levenberg-Marquardt BA；readBA 读回 → 用 K 重新投影算 dist1/dist2
 188-220 while 循环：按 90 百分位重投影误差迭代剔除离群点并重跑 BA（至少保留 MinimumNumMatches=50）
 234     triangulation(defaultPara,R,T,x_calib)    ← 线性最小二乘（TriLeastSquare=1）解 lamda
 239-244 DProj = D./|x_calib|;  UniformDepthScale(DProj, lamda, 1)  → DepthScale1/2
           └─ ★ 这一步是"单目深度 ↔ 三角化深度"的尺度对齐：解 min |D*scale - lamda|_1
              用 YALMIP 的 solvesdp（旧 API）+ SeDuMi（当前缺失）
 250-254 Pair.lamda=[λ1;λ2]; Pair.DepthScale=[s1;s2]; Pair.R=R; Pair.T=T; Pair.Xim=匹配点
```

> **`Pair.DepthScale` 的物理含义**：`单目深度 × DepthScale(k) = 该图的三角化（公制）深度`。整个多图拼接的尺度一致性就是靠它逐对传播的（见 `README:1-17`）。

#### 2.3.2 `PairReInferenceSepRender.m` —— "怎么把两张图各自变成立体网格并摆到同一坐标系"

`Inference\PairReInferenceSepRender.m:39`：

```
 59-62   x_calib = K^{-1} [Pair.Xim; 1]；TriDepth1/2 = Pair.lamda
 65-85   尺度自检：若 |单目深度 - 三角化深度| < |DepthScale·单目深度 - 三角化深度|，
         说明 DepthScale 方向反了 → 把 FitDepth/RawDepth 除以 DepthScale（打印 'Wrong Scaling'）
 87-94   GroundLevel = CalGroundLevel(...)（仅首对）或从 ModelStatus 读
 96-97   D1/IND1, D2/IND2 = PorjPosi2Depth(...)      ← 把匹配点映射到 55×305 深度图的下标
 102-114 Default 结构体（55×305、fx/fy/Ox/Oy、MinTriEffectPercent、TriCountSupThre=0.1×匹配数）
 117-192 ── 第一张图 ──
         ASupMatched = Sup(IND1)'；剔除 sky(=0)；
         ARayMatched = 归一化射线；ADepth_modified = TriDepth1·|x|/DepthScale(1)  ← 回到"单目局部尺度"
         Aconstrain = 以前的 Constrain（累加）
         PlaneParaMRFTriangulateOneShot(Default, Rotation, Translation, ...)
           └─ LearningCode 里 1304 行的巨型函数：平面参数 MRF + L1 优化 + 三角化约束 +
              超像素合并 → 输出 FitDepth / PlaneParaInfo / Position3DFited
              内部调 WrlFacestHroiReduce（mex）生成 <OutPutFolder>/<Img>/<Wrl>_<Img>1st.wrl
         save data/<Img>/<Wrl>_<Img>_NonMono.mat   ← 带再推断结果的模型（下次 SingleModelInfo 直接读）
         BuildVrmlMetaModel(FlagFirstPair, OutPutFolder, <OutPut>/<Wrl>.wrl, './<Img>/<...>.wrl', Q, T, Scale)
           └─ ★ 生成顶层 meta-WRL：Transform{translation T, scale S, children Transform{rotation Q, Inline{url}}}
 194-257 ── 第二张图：同样的流程，但 ──
         R = Rotation * Pair.R'                                   ← 全局旋转复合
         T = Translation + Rotation*(-Pair.R'*(Pair.T/Pair.DepthScale(1)*UniScale))  ← 全局平移复合
         Scale = Pair.DepthScale(2)/Pair.DepthScale(1)*UniScale    ← 全局尺度复合
         BuildVrmlMetaModel(0, ...)  → 追加到同一个 meta-WRL
 262     SaveModelSatus(defaultPara, Wrlname, {Img1,Img2}, GroundLevel, R, T, Scale, FlagFirstPair)
```

**这里就是"多图拼接"的全部秘密**：每张图有自己的局部模型（自己的尺度），
拼接 = 逐对复合的 `(R, T, Scale)` 写进 `Transform{translation, scale, rotation}`，
VRML 的 `Inline` 机制让每个人工观察者看到的是一个场景。

### 2.4 多图拼接的完整数据流（一张图总结）

```
jpg ──[surfFeature_thre.sh → surf.ln]────────────────→ surf/<Img>.surf / .surfDense
    ──[convert(ImageMagick) jpg→pgm]──────────────────→ pgm/<Img>.pgm
jpg ──[exifread]──→ ImgInfo.ExifInfo
    ──[.ubx $GPGGA]─→ ImgInfo.Geo           ┐
    ──[info/*.txt]──→ ImgInfo.Rw            ├→ InitPoseMeas → 粗糙 (R,T) 先验
    ──[.kml + AllXWorld]→ ImgInfo.X_world   ┘
<Img>.jpg ──[OneShot3dEfficient]──→ <Img>__AInfnew.mat (FitDepth 55×305, Sup, Ray, maskG, maskSky, MultiScaleSupTable)

对每一对 (A,B):
  surf(A),surf(B),DepthA,DepthB,先验(R,T)
    → CalMatchSearchRegin → RConS_*.txt
    → symmatchRConS_thre.ln → surf_matches/A-B.match_RConSDense_*
    → GeneralRansac/getFnpt → F → E → EstPose → (R,T,λ1,λ2)
    → eucsbademo(BA) → (R,T) 精化 → triangulation(λ)
    → UniformDepthScale → DepthScale1/DepthScale2      ★ 单目↔公制 的桥
    → Pair{R,T,lamda,DepthScale,Xim}

  Pair + ImgInfo(A).Model + ImgInfo(B).Model
    → [首对] CalGroundLevel → GroundLevel
    → PlaneParaMRFTriangulateOneShot(A)  → A 的网格 + <Out>/A/<Wrl>_A1st.wrl
    → PlaneParaMRFTriangulateOneShot(B)  → B 的网格 + <Out>/B/<Wrl>_B1st.wrl
    → BuildVrmlMetaModel → <Out>/<Wrl>.wrl（顶层，Inline 引用上面两个）
    → SaveModelSatus → data/ModelStatus/<Wrl>.mat : [ {ImgName,R,T,Scale,GroundLevel}, ... ]

  [Refinement] 遮挡检测 → 遮挡感知 SURF 匹配 + 互相关匹配 → 再三角化
    → AddMatch2Model → model.Constrain（新的深度约束）
    → SingleImgReInference(A/B) → 重新出网格与 wrl → 更新 meta-WRL 与 ModelStatus
```

### 2.5 数据结构与文件命名约定

按 `image3dstiching\README`（该文件是原作者的变量字典，很值得读）：

| 文件 | 内容 |
|---|---|
| `data/ImgInfo.mat` | `ImgInfo` 结构数组：`.ExifInfo`、`.Geo`、`.Rw`（Pitch/Yaw/Roll）、`.X_world`、`.Model` |
| `data/<Img>/<Wrl>_<Img>_NonMono.mat` | `model`：再推断后的单图模型（`Depth.FitDepth`/`RawDepth`、`Ray`、`Sup`、`maskG`、`maskSky`、`PlaneParaInfo.*`、`Constrain.*`、`ConstrainOccluMatch.*`） |
| `data/<Img>/<Img>__AInfnew.mat` | `OneShot3dEfficient` 的原始输出（FitDepth/RawDepth/Sup/Ray/...） |
| `surf/<Img>.surf` / `.surfDense` | SURF 特征（**第一行是每点的分量个数**，`readSurf.m:56` 用 `str2num(g)+5` 反推行数） |
| `surf_matches/<A>-<B>.match_RConS[Type]_<abs>_<ratio>` | 匹配对（2 或 3 列 × N；第 3 列是 UniqueRatio） |
| `data/<A>_<B>_PoseMatch.mat` | `Pair`, `Matches`, `fail` |
| `data/<A>_<B>_PairNew.mat` | 精化后的 `PairNew` |
| `data/<A>_<B>_PairNew_OccluDetect_Match.mat` / `_Ray.mat` | 遮挡检测结果 |
| `data/<A>_<B>_SurfOccluMatches.mat` / `_CorrMatches.mat` | 遮挡感知匹配 |
| `data/ModelStatus/<Wrl>.mat` | `ModelStatus(i) = {ImgName, GroundLevel, R, T, Scale}` ← **全局位姿表** |
| `<OutPutFolder>/<Wrl>.wrl` | 顶层 meta-WRL（只有 Transform/Inline） |
| `<OutPutFolder>/<Img>/<Wrl>_<Img>1st.wrl` | 每张图自己的网格 |
| `data/ModelStatus/` vs `data/ModelStatus` | ⚠ 见 §5 逻辑 bug |

---

## 3. 关键模块逐个说明

### 3.1 `image3dstichingSetPath.m`（`addpath` 脚本）

`addpath(genpath('./'))` 后依次加 `third_party` 下的库。**它引用的目录有 4 个在磁盘上不存在**：

| 行 | 引用 | 磁盘实际 |
|---|---|---|
| `:54` | `../third_party/fmatrix` | **不存在**（`getFnpt`、`EnsembleRansac`、`fundistEnsmble`、`isdegenerate` 很可能原在此） |
| `:60` | `../third_party/missing-dat` | 实际叫 `missing-data`（少了 `a`）→ 路径没加上 |
| `:64` | `../third_party/sift` | **不存在**（`plotmatches`、`imreadbw` 的原始出处） |
| `:79` | `../third_party/RectifKitE` | **不存在**（实际叫 `Rectification`） |
| `:82` | `../third_party/normxc_cpp` | **不存在**（`normxcorr2_mex` 的出处） |

### 3.2 `FlagSetup.m` / `FlagSetupTestPairNew.m` / `Stiching3dParameterSetup.m`（三个脚本，执行顺序有讲究）

- `FlagSetup.m` 与 `FlagSetupTestPairNew.m` 都是**脚本**（无 `function` 行），定义 16~20 个 `Flag.*` 字段。
- `Stiching3dParameterSetup.m:71` 有 `defaultPara.Flag = Flag;` —— 所以**必须先跑 FlagSetup\*，再跑 Stiching3dParameterSetup**。
- ⚠ `FlagSetup.m` 少了 `MetricRecon` 需要的 9 个字段（见 §5.A 的 **B-3**）；只有 `FlagSetupTestPairNew.m` 是全的。
- `Stiching3dParameterSetup.m` 里有**写死的相机内参**（`:56-59`，来自 Kyle 的 1704×2272 相机：`fx=2407.33, fy=2400.21, Ox=1110.71, Oy=833.72`），并构造 `K = [[fx,0,Ox],[0,-fy,Oy],[0,0,1]]`（**注意 y 轴取负**，与后面的 `NegI=diag([1 1 -1])` 配套）。
- `defaultPara.TriLeastSquare = 1`（`:94`）→ `triangulation` 走线性最小二乘分支，**不依赖 YALMIP**。
- `defaultPara.OcclusionRatioThre = 1.1`（`:132`）、`MaxUniqueRatio = 50`、`PostFixStrAfter = 'PairNew'`。

### 3.3 `SingleModelInfo.m`（单目深度来源，3 级回退）

```
:48  存在 data/<Img>/<Wrl>_<Img>_NonMono.mat ?  → load model（已是"再推断"版本）
:55  否则存在 data/<Img>/<Img>__AInfnew.mat ?  → 只清理
:57  否则 cd ../LearningCode; OneShot3dEfficient(ImgPath, OutPutFolder, taskName, ScratchFolder, ParaFolder, Flag)
:65  cd ../image3dstiching                      ← 切回来
:67  CleanUpMonoInfo2MultiInfo(defaultPara, ImgName)
```

### 3.4 `CalMatchSearchRegin.m`（★ 让 SURF 匹配"可控"的关键，300 行）

把"先验位姿 + 单目深度"变成 C++ 匹配器的搜索框：

1. `:62-63` 每点的深度搜索区间 `[D/MaxRatio, D*MaxRatio]`（`MaxRatio=300`），再夹到 `[Closestdist, FarestDist]`；
2. `:65-101` 用"在相机2中深度=0 / 深度=1"的临界条件进一步收缩区间（分段处理 `Depth_zero ≥ Depth_one` 两种情形；**可疑符号问题见 §5.B 的 B-64，收紧被覆盖的问题见 B-65，边界未夹取见 B-66**）；
3. `:104-117` 把区间两端的 3D 点各自投到另一相机，得到目标图上"最近/最远"两个像点，再沿两者连线方向外扩 `NegativeDepthTolerence`；
4. `:120-153` `FlagRotate=1` 时构造**旋转矩形**（长边 = 两端点距离，短边 = `VertVar*max(H,V)`）× 4 个角点 → 取轴对齐包围盒 `RoughConS`；
5. 用 `Vector2Ipoint` 写成文本，交给 `symmatchRConS_thre.ln`。

### 3.5 MATLAB ↔ C++ 之间的"约束文件"协议（理解 SURF 匹配的关键）

MATLAB 不直接实现 SURF 匹配，而是**把搜索框写成文本文件**，C++ 程序读它。协议由 `useful\Vector2Ipoint.m` 定义：

```
Vector2Ipoint(V, Fdir, name)  →  Fdir/<name>.txt
  第 1 行:  size(V,1)+1        ← 每点的分量数 + 1（Ipoint 格式要求）
  第 2 行:  size(V,2)          ← 点数 N
  之后 N 行: 6 个 0 + V(:,i) 的浮点数
```

| 文件 | 写出位置 | 内容 | 谁读 |
|---|---|---|---|
| `surf/RConS_<Img>.txt` | `PoseMatchEst.m:88-89`、`MatchPointsGivenOcclusion.m:106-107` | 8×N：`[Rc(4×N); ConS(4×N)]` = 旋转矩阵分量 + 原点(2) + 尺寸(2) | `symmatchRConS_thre.ln`（`-S1/-S2`） |
| `surf/RConSRough_<Img>.txt` | 同上 `:90-91`、`:108-109` | 4×N：轴对齐包围盒 `[xmin;xmax;ymin;ymax]` | 同上（`-RS1/-RS2`） |

搜索框有两种生成器：
- `match\CalMatchSearchRegin.m`（全局先验 R,T + 单目深度）→ 用于**初次** SURF 匹配；
- `useful\EndPoint2BoxConS.m`（由遮挡检测给出的"端点对"→ 沿极线外扩 1.25×、短边取 `VertVar*max(H,V)*0.1`）→ 用于**遮挡感知**匹配（`MatchPointsGivenOcclusion.m:77-84`）。

C++ 侧 `symmatchRConS_thre.ln` 的参数（`match\surfMatchRConS.sh:70-80`）：
`-abs`（绝对阈值，`defaultPara.AbsThre=0.2`）、`-ratio`（比率阈值 0.6）、`-S1/-S2`（旋转框）、`-RS1/-RS2`（粗略框）、`-k1/-k2`（`.surfDense` 特征）、`-s`（对称）、`-im1/-im2`、`-o`（可视化输出）、`-c`。
输出经 `sed` 清洗后落到 `surf_matches/<A>-<B>.match_RConS<Type>_<abs>_<ratio>`。

### 3.6 `surf\MakeSureSurfDone.m` + `surf\surfFeature_thre.sh` + `third_party\SURF-V1.0.8`

```
MakeSureSurfDone.m:44   system('ls Fdir/surf/<Img>.surf')       ← Unix 用法：status~=0 表示"没有"
                   :48   system('./surf/surfFeature_thre.sh Fdir Img 30000 _')
                   :51   system('ls Fdir/surf/<Img>.surfDense')
                   :55   system('./surf/surfFeature_thre.sh Fdir Img 15000 Dense')
```
`surfFeature_thre.sh` 内部：`convert`（ImageMagick）把 `jpg` → `pgm`，再调 `../../third_party/SURF-V1.0.8/surf.ln`。
`third_party\SURF-V1.0.8\` 里有 **8 个 C++ 源**（`main.cpp` = surf，`symmatchRConS_thre.cpp`，`OcluMatchRConS_thre.cpp`，`symDenseMatch.cpp`…）
和**8 个预编译 `.ln`**——但 `.ln` 全部是 `7F 45 4C 46 01` = **ELF 32-bit Linux 可执行文件**（各约 3.5 MB，静态链接），Windows 不能运行。
构建方式：`Makefile:32-50`，`g++ -march=pentium4 -mfpmath=sse -msse* -static libSurf.a`。

### 3.7 `SparseBAWraper.m` + `readBA.m`（两视图稀疏 BA）

```
SparseBAWraper.m:58  [axis_angle, qauternion] = Rotation2Q(R)      ← 四元数
                :62  写 Fdir/info/cams     — 第 1 行是参考相机 [1 0 0 0 | 0 0 0]，第 2 行是 q + T
                :69  写 Fdir/info/pts      — 每点 'X Y Z nframes 0 x0 y0 1 x1 y1'
                :82  写 Fdir/info/calib    — K1 的三行
                :96  system('../third_party/sba-1.3/demo/eucsbademo <info>/cams <info>/pts <info>/calib > <info>/<A>-<B>.out')
                :99  [NewR NewT NewX_im NewX_obj] = readBA(out)
                :102 用 K1/K2 对 BA 后的 3D 点重新投影 → dist1/dist2（后续剔除离群点用）
```
`readBA.m:44-51` 先 `fgetl` 跳 7 行表头，再 `fscanf(...,'%f',[7 Inf])` 读相机（每相机 7 个数）、`[3 Inf]` 读点、`[4 Inf]` 读投影。
**BA 只有 2 个相机** → 这就是"没有全局 BA"的直接证据。

### 3.8 `Occlu\FindOccluPair.m` + `FindOccluPoint.m`（遮挡检测 ★ 这是多图拼接里最"物理"的一步）

关键认识：**所有遮挡推理都在 55×305 的深度图/平面参数域做，不在 1704×2272 的像素域**。

```
FindOccluPair.m:39-41  16 个输出 × 6 个输入，返回 (方向1→2, 方向2→1) 两组
              :68-73   把两图 PlaneParaInfo 换算到全局尺度
                         PlanePara /= GlobalScale(i);  FitDepth *= GlobalScale(i);  Position3DFited *= GlobalScale(i)
                         ★ :72 把图片 2 乘了 GlobalScale(1)（bug B-14）
              :76-77   转到 Make3D 的相机约定：把 Position3DFited 的 z 取负
              :87-110  候选"场"点集合 = 所有 SupOri≠0（会被渲染）的深度图格子；
                       它们的像素位置**由 Ray 网格反推**（用 a_default=2272/fx、
                       b_default=1704/fy、Ox_default=1-Ox/2272 把 K 反解出来）
              :114-144 SurfFlag=1 时，把 SURF 特征点的平面参数代入求深度：
                         Depth = 1 / Σ(PlanePara(:,Sup2Para(SupEpand(IND))) .* ray)
              :147-150 F1 = inv(K2)' * [T]_x * R * inv(K1)      ← 由 R,T 直接构造 F
              :152-155 → FindOccluPoint(...)  (方向 1→2)
              :177-194 反向再做一遍（Pair2 = {R', -R'T}, F1'）  (方向 2→1)
```

`FindOccluPoint.m`（射线投射核心，12 个输入 6 个输出）对每个目标点做 4 步：

1. **对极线预筛**：`|l̂ᵀ[x;y;1]| ≤ 0.1·max(ScaleImg)`；
2. **重投影**：把目标点的 3D 点推进场相机 `K2·(R·X + T)`，再用 `Point2ImageRange` 沿极线把它夹到图像边界；
3. **到射线的距离预筛**：把场点搬到目标坐标系（`X_t = R'X_f − R'T`），算到目标像素射线的垂距 `dist = ‖u·X − P‖`（`u = X'P/X'X`），只留 `dist < MaxFieldPointDist2Ray`，并按 dist 排序；
4. **射线—三角形求交**：按排序遍历候选格子，把该格的 1–3 个相邻深度图四边形拆成三角形（拆分方向由对角格的 `SupOri` 决定），用 `SolveOccluPoint` 解
   `[X1 X2 X3 −ray]·[a;b;c;α] = [0;0;0;1]`（重心坐标 `a+b+c=1`，`α` = 沿射线的深度），
   `rcond<1e-16` 拒绝；第一个 `a,b,c ≥ 0` 的三角形被接受，`OccluStorageScript`（**一个被函数当子程序调用的 script**）把
   `POriReproj / α(=OcluDist) / 遮挡者像素 / 遮挡者格子下标` 写回调用者 workspace。

返回值语义：`PointDepth` = 目标点自身深度，`OccluDist` = 沿同一射线的**另一个**表面的深度。
所以 `PointDepth/OccluDist > 1.1` 的含义是"另一张图认为这条射线上有个近得多的表面"→ 遮挡。

### 3.9 `Refinement\*`（遮挡感知匹配 + 互相关匹配 + 匹配去冗）

- **`MatchPointsGivenOcclusion.m`**（20 参数）：把遮挡检测给出的 `(POriReproj, FieldOccluPix)` 解释为**场图像上极线段的两个端点**——
  真实对应点必须落在这两点之间。用 `EndPoint2BoxConS` 把该线段变成有向矩形（沿极线外扩 1.25×、短边 `VertVar·max(H,V)·0.1`），
  `Vector2Ipoint` 写成 `RConS_*.txt`，`system('./surfOccluMatch.sh ...')` → `OcluMatchRConS_thre.ln`，
  读回 `*OccluDense*` 匹配，`EpipoPrune` 按极线残差筛，最后 `triangulation` + `AddMatch2Model`。
- **`CorrMatchPointsGivenOcclusion.m`** → **`Occlu\CorrolationMatch.m`** → **`Occlu\FindTarget.m`**：纯归一化互相关路线（不调外部程序）。
  `CorrolationMatch` 以目标点为中心裁小块（`TargetSize ≈ [Iy/55, Ix/305]`，约 31×7 px），
  用 `PickAnchorPoint` 按梯度挑锚点，按遮挡线段定义搜索框，然后 `FindTarget` 对
  `minRatio:0.1:maxRatio` 的每个尺度做 `imresize` + `normxcorr2`（或 `normxcorr2_mex`），
  **把偏离极线超过 `0.05·max(ImgScale)` 的相关值全部置 0**，取 `extrema2` 的前两个峰作为
  `[最佳相关; 次佳相关]`（比值即置信度），最后 `CleanMatch` 做一对一约束。
- **`CleanMatch.m`**：用场点两两距离矩阵（`MatchDistThre=10²`）在局部邻域内按相关系数贪心保留"唯一"匹配；
  `MetricRecon.m:255-257` 做**正反两次**（交换 `[1 2]`/`[3 4]` 行）取交集 → 双向一致。
- **`RedundentPlanePickByPlaneParameter.m`**（`Type='remove'` 路线）：同一条射线上若两个平面都声称存在表面，
  比较 `|n·ray|`（法向与射线的对齐度），把**对齐度差**的那个 `SupOri=0`（= 不渲染）→ 这就是"遮挡区域剔除"。
  注意同名函数在 `RedundentPlanePick.m` / `RedundentPlanePick_beforeJuly.m` 里各有一份不同实现（见 B-99）。

### 3.10 `Inference\PairReInferenceSepRender.m` / `SingleImgReInference.m` / `ReInference.m`

三者都是"给定（全局）位姿 + 三角化深度约束，重跑单图平面参数 MRF 推断"的包装：
- `SingleImgReInference`：把 `model.Constrain`（成对匹配约束）与 `model.ConstrainOccluMatch`（精化匹配约束）拼起来，调 `PlaneParaMRFTriangulateOneShot`，`save` 回 `_NonMono.mat`；
- `PairReInferenceSepRender`：两张图各做一次，顺便 `BuildVrmlMetaModel` 与 `SaveModelSatus`；
- `ReInference.m`：更底层的实现（构造稀疏约束矩阵 `PosiM`/`PosiTriangulatedM`/`PosiSampledGroundM`），已被上面两个包装函数取代。

`PlaneParaMRFTriangulateOneShot.m`（LearningCode，1304 行）是**整条管线最终的"几何求解器"**：
输入单目深度/超像素/射线/平面参数 + 三角化深度约束 + 接地水平，输出
`FitDepth`、`PlanePara`、`SupEpand`、`Position3DFited`、`PositionTex`（VRML 纹理坐标），并调 `WrlFacestHroiReduce`（mex）写 `.wrl`。

### 3.11 批量/调试脚本

| 脚本 | 用途 |
|---|---|
| `Batch\ChainListModel.sh` / `ChainListModelCorr.sh` | ★ 全自动"链式"多图重建（后者多精化） |
| `Batch\PairListModel.sh` | 手动给 `PairList`，不精化 |
| `Batch\PairModel.sh` / `Model*.sh` | 单对 / 特定数据集；**这些全部有 `main()` 参数个数 bug** |
| `Batch\Match.sh` / `Match3MainQuid.sh` | 只跑匹配（`MatchByPairList` → `GenMatches`） |
| `Batch\Occlu*.sh` | 只跑遮挡/精化各阶段（`OcclusionRefinement` / `OcclusionSurfMaches` / `OcclusionRemoveRefineMent`） |
| `developmentTool\TestScript.m` / `TestChainScript.m` | ★ 最推荐的"在 MATLAB 里手工复现"样例 |
| `match\TrackBuilding.m` / `GenMatchList.m` | "特征轨迹"路线的雏形，**未被主管线调用**（只有 `developmentTool\EvaluateMatchesTracks.m:65` 用） |

---

## 4. Bug 清单 A：Windows / 新 MATLAB 兼容性

> 约定：`status` 表示 `system()` 返回值；代码里普遍用 `if system('ls X')` ⇒ **文件不存在** 时进入分支。
> 这在 Linux 上靠 shell 语义成立，Windows 上 `ls` 不存在 → `'ls' 不是内部或外部命令` → `status = 1`（恒定非零）⇒ **逻辑恒定走"文件不存在"分支**（每次都重算），或反过来让判断完全失效。

### 4.1 `system()` 里的 Unix 命令（`ls` / `cp` / `sed` / `mkdir` / `gzip`）

| # | 文件:行号 | 命令 | 问题 | 建议修复 |
|---|---|---|---|---|
| A-1 | `main.m:56` | `system('ls Fdir/data/ModelStatus/')` | 用 `ls` 判存在性 | `if ~isfolder(...)` |
| A-2 | `main.m:58` | `system('mkdir ...')` | `mkdir` 在 cmd 里能跑但路径含空格/正斜杠会失败 | `mkdir(...)`；`isfolder` |
| A-3 | `main.m:60` | `system('ls Fdir/info/')` | 同上 | `isfolder` |
| A-4 | `main.m:62` | `system('mkdir .../info/')` | 同上 | `mkdir` |
| A-5 | `MetricRecon.m:93` | `system('ls .../NonMono.mat')` | 判存在性 | `isfile` |
| A-6 | `MetricRecon.m:94` | `system('ls ...')` | 同上 | `isfile` |
| A-7 | `MetricRecon.m:118` | `system('ls ..._OccluDetect_Match.mat')` | 同上 | `isfile` |
| A-8 | `MetricRecon.m:150` | `system('ls ..._SurfOccluMatches.mat')` | 同上 | `isfile` |
| A-9 | `MetricRecon.m:175` | `system('ls ..._PairNew.mat')` | 同上 | `isfile` |
| A-10 | `MetricRecon.m:193` | `system('ls ..._OccluDetect_Ray.mat')` | 同上 | `isfile` |
| A-11 | `MetricRecon.m:224` | `system('ls ..._CorrMatches.mat')` | 同上 | `isfile` |
| A-12 | `MetricRecon.m:307` | `system('ls Path')`（meta wrl 是否已存在） | 同上 | `isfile` |
| A-13 | `MetricRecon.m:336` | `system('ls Path')` | 同上 | `isfile` |
| A-14 | `SingleModelInfo.m:48` | `system('ls Scratch/<Img>/<Wrl>_<Img>_NonMono.mat')` | 同上 | `isfile` |
| A-15 | `SingleModelInfo.m:55` | `system('ls Scratch/<Img>/<Img>__AInfnew.mat')` | 同上 | `isfile` |
| A-16 | `useful\SaveModelSatus.m:42` | `system('ls .../ModelStatus/<Name>.mat')` | 同上（决定"新建还是续写"→ 判错会**覆盖整个模型表**） | `isfile` |
| A-17 | `Occlu\LoadPoseMatch.m:42` | `system('ls ..._PoseMatch.mat')` | 同上 | `isfile` |
| A-18 | `Occlu\LoadPoseMatch.m:43` | `system('ls ..._PoseMatch.mat')`（反序） | 同上 | `isfile` |
| A-19 | `PosrEst\PoseMatchEst.m:95` | `system('ls ...matchRConSDense_*.mat')` | 同上 | `isfile` |
| A-20 | `PosrEst\PoseMatchEst.m:97` | 同上（反序） | 同上 | `isfile` |
| A-21 | `PosrEst\PoseMatchEst.m:106` | `system('ls ...matchDense_*')` | 同上 | `isfile` |
| A-22 | `PosrEst\PoseMatchEst.m:108` | 同上（反序） | 同上 | `isfile` |
| A-23 | `surf\MakeSureSurfDone.m:44` | `system('ls Fdir/surf/<Img>.surf')` | 同上 | `isfile` |
| A-24 | `surf\MakeSureSurfDone.m:51` | `system('ls Fdir/surf/<Img>.surfDense')` | 同上 | `isfile` |
| A-25 | `useful\MakeSureSurfDone.m:44` | `system('ls ...')`（`dir()` 混用版本，见 B-9） | 同上 | `isfile` |
| A-26 | `info\ExifExtractDir.m:42-44` | `system('mkdir Fdir/Wrl/')`、`'/data/'`、`'/ModelStatus/'` | `mkdir` + **路径写错**（见 B-10） | `mkdir` |
| A-27 | `info\ExifExtractDir.m:54-55` | `system('mkdir Fdir/Wrl/<Img>')` 等 | 同上 | `mkdir` |
| A-28 | **`Occlu\FindOccluPair.m:175`** | **`save /afs/cs/group/reconstruction3d/scratch/testE/OccluPointFind.mat`** | 命令行语法 `save <路径>`，且是 `/afs/` 绝对路径 + **保存整个 workspace** | 删除（调试残留）；确需保存用 `save(fullfile(out,'x.mat'),'vars')` |
| A-29 | **`Occlu\FindOccluPair.m:200`** | 同上 | 同上 | 同上 |
| A-30 | `useful\BuildVrmlMetaModel.m:71` | `system(['sed ' a ',' b 'd ' Path '> ' Fdir '/temp.wrl'])` | `sed` 不存在 | 用 MATLAB `fileread`/`textscan` 重写删行逻辑 |
| A-31 | `useful\BuildVrmlMetaModel.m:72` | `system(['cp .../temp.wrl ' Path])` | `cp` 不存在 → **meta-WRL 里旧 Inline 删不掉，越跑越多份** | `copyfile` |
| A-32 | `useful\BuildVrmlMetaModel.m:70` | 裸字符串表达式 `['sed ' ...]`（漏了 `system(...)`） | 死代码/无效 | 删除 |
| A-33 | `useful\NewVrmlByPick.m:58` | `system(['sed -n a,b p < ' Path ' >> ' OutDir ...])` | `sed` | 用 MATLAB 读行写入 |
| A-34 | `useful\Indep_Mono_Model_CheckRT.m:60,63` | `system(['cp ...jpg ' OutPutFolder ...])` | `cp` | `copyfile` |
| A-35 | `BundleAdjustment\SparseBAWraper.m:96` | `system(['../third_party/sba-1.3/demo/eucsbademo ...'])` | **二进制不存在**；且是相对于 CWD 的路径（只有在 `image3dstiching/` 下才对） | 编译 `eucsbademo.exe`；改用 `fullfile(fileparts(mfilename('fullpath')),'..','..','third_party','sba-1.3','demo','eucsbademo.exe')` |
| A-36 | `BundleAdjustment\SparseBAWraper.m:100` | `system(['rm ' ...])`（已注释） | `rm` | — |
| A-37 | `surf\MakeSureSurfDone.m:54,66`；`useful\MakeSureSurfDone.m:48,55` | `system('./surf/surfFeature_thre.sh ...')` | 无 bash / 无 `.sh` 关联 | 改为直接 `system('"...surf.exe" ...')` 或重写为 MATLAB |
| A-38 | `PosrEst\PoseMatchEst.m:100,111` | `system('./surfMatchRConS.sh ...')`（先 `cd match`） | 同上 | 同上 |
| A-39 | `match\DenseMatch.m:65`、`match\GenMatches.m:74`、`Refinement\MatchPointsGivenOcclusion.m:119` | `system('./surfMatchRConS.sh ...')` / `'./surfOccluMatch.sh ...'` | 同上 | 同上 |
| A-40 | `Batch\*.sh`（14 个） | `matlab -nojvm -nodisplay`、`qsub -l arch=i686`、`cat`、`setenv`、`$PBS_O_WORKDIR` | Linux/PBS 专用 | 改写 `.bat`/`.ps1`，`matlab -batch "..."` |
| A-41 | `match\surfMatchRConS.sh:70` 等 8 个 `.sh` | `../../third_party/SURF-V1.0.8/symmatchRConS_thre.ln` | **ELF32 Linux 二进制** | 交叉编译/重写为 Windows `.exe`，并改写相对路径 |
| A-42 | `match\surfMatchRConS.sh:78-80` | 管道 `sed -e 's/...//g' \| sed '$d'` | `sed` | 在 MATLAB 里做字符串清洗 |
| A-43 | `surf\surfFeature_thre.sh`（`convert` 调用） | ImageMagick `convert jpg→pgm` | Windows 无 `convert`（且 `C:\Windows\System32\convert.exe` 是 **FAT→NTFS 转换器**，误调会出事） | MATLAB `imread`+`imwrite` 生成 pgm |
| A-95 | **`surf\surfFeature_thre.sh:72`** | `../third_party/SURF-V1.0.8/surf.ln` —— **少一层 `../`**。同目录的 `surfFeature.sh:64`、`surfFeatureDir.sh:65` 都写 `../../third_party/...`。而 `MakeSureSurfDone.m:54` 是 `cd` 在 `image3dstiching\` 下执行 `./surf/surfFeature_thre.sh`，所以 `../third_party` 解析成 `image3dstiching\third_party`（不存在） | 改成 `../../third_party/...`；更稳妥用 `$(dirname "$0")/../../third_party/...` |
| A-96 | `surf\surfFeatureDir.sh:70-72` | 文件尾部有 3 行 `~`（vi 残留）—— bash 会把 `~` 展开成 `$HOME` 并尝试**执行**它 → 报 "Is a directory" 且整个脚本返回**非零退出码** | 删掉这 3 行 |

### 4.2 写死的 `/afs/` 绝对路径

| # | 文件:行号 | 路径 | 影响 | 建议 |
|---|---|---|---|---|
| A-44 | **`LearningCode\Inference\PlaneParaMRFTriangulateOneShot.m:861`** | `save('/afs/.../PlaneParaPics.mat',...)` | 目前被 `PlaneParaSegmentationFlag=false`(`:67`) 挡住，**一旦打开就必崩** | `save(fullfile(Default.OutPutFolder,'PlaneParaPics.mat'),...)` |
| A-45 | `LearningCode\Inference\PlaneParaMRFTriangulateOneShot.m:1297` | 同上 | 同上 | 同上 |
| A-46 | `Stiching3dParameterSetup.m:69` | `defaultPara.ParaFolder = '/afs/.../Para/'` | **单目模型参数找不到 → `OneShot3dEfficient` 失败** | 指到 `E:\Make3D\matlab\Parameters\` |
| A-47 | `Stiching3dParameterSetup.m:86-87` | 注释里的 `/afs/` Scratch/OutPut | 已被 `:85,:88` 覆盖，仅注释 | 清理 |
| A-48 | `TestVersion\MainProcess.m:56-58` | `ScratchFolder/OutPutFolder/ParaFolder` = `/afs/...` | 该入口整体不可用 | — |
| A-49 | `TestVersion\MetricRecon_v1.m:55,71,81,82` | 同上 | 同上 | — |
| A-50 | `useful\calDepthError.m:39`、`useful\TestEstPose.m:42` | `Fdir` / `load /afs/...` | 调试脚本 | — |
| A-51 | `Batch\*.sh:50-53`（14 个） | `Fdir = '/afs/.../TestMultipleImage/...'` | 数据集路径 | 改成 Windows 路径 |
| A-52 | `Batch\OneTaskPairModel.pl:5` | perl 脚本里的 `/afs/...` | 未使用 | — |
| A-53 | `LearningCode\InitialPath.m:90,97,103,109` | 注释掉的 `/afs/`（cvx/yalmip/SeDuMi） | 仅注释；但**实际指向的本地目录有 2 个不存在** | 见 A-58 |

### 4.3 新 MATLAB 已删除/改名的函数与旧 API

| # | 文件:行号 | 用法 | 现代 MATLAB 状态 | 建议 |
|---|---|---|---|---|
| A-54 | `info\ExifExtractDir.m:49` | `exifread(...)` | **函数在整个仓库中未定义**，且现代 MATLAB 没有 `exifread` | 改用 `imfinfo` / 自己解析 Exif，或从 File Exchange 取 `exifread` 放入 path |
| A-55 | `Stiching3dParameterSetup.m:95` | `sdpsettings('solver','sedumi',...)` + 之后所有 `solvesdp` | **旧 YALMIP API**（`solvesdp`/`set`）在 2020 之后的 YALMIP 已移除；而且**仓库里根本没有 SeDuMi**（`third_party\opt\SeDuMi_1_1R3` 缺失） | 二选一：① 把 3 个文件换到新 API（`optimize(Constraint,Objective,ops)`，约束用 `>=` 直接比较而非 `set()`）；② 把 `UniformDepthScale`/`MetricReconEstPose`/`EstDepMatchDist` 的手写 1-D L1 问题改成解析解（`median(D.\lamda)` 或 `fminsearch`），彻底去掉 YALMIP |
| A-56 | `useful\UniformDepthScale.m:43-46` | `sdpvar` / `set` / `solvesdp` / `double(sdpvar)` | 旧 API | 见 A-55；此函数**每次成对重建都会调用 2 次**（`PoseMatchEst.m:243-244`）→ 必须解决 |
| A-57 | `useful\triangulation.m:60-66` | `sdpvar` / `set` / `solvesdp` | 旧 API | 默认 `TriLeastSquare=1` 走线性分支（`:42-58`），可先不管；但若某处传 0 就会崩 |
| A-58 | `useful\MetricReconEstPose.m:44-78` | 同上（`set`/`solvesdp`/`sdpvar`） | 旧 API | 仅 `TestVersion\MainProcess.m` 用 → 随该入口一起废弃 |
| A-59 | `ransac\EstDepMatchDist.m:61-67`、`useful\Rescale.m:41-42`、`useful\calDepthError.m:97-98`、`TestVersion\MainProcess.m:54,226-229` | 同上 | 旧 API | 同上 |
| A-60 | `LearningCode\InitialPath.m:98` | `addpath(genpath('../third_party/opt/yalmip'))` | 加的是 **2007 年版 YALMIP**（`solvesdp.m` 在根目录）。它本身在现代 MATLAB 上大概率跑不起来（旧 `eval`/`@` 语法、`isstr` 等） | 换新版 YALMIP（且新 API），或按 A-55 彻底去掉 |
| A-61 | `LearningCode\InitialPath.m:104` | `addpath(genpath('../third_party/opt/SeDuMi_1_1R3'))` | **目录不存在** | 安装 SeDuMi（含 64 位 mex），或按 A-55 去掉 |
| A-62 | `LearningCode\InitialPath.m:91` | `addpath('../third_party/opt/cvx')` + `cvx_setup` | **目录不存在**（`CvxFlag=false` 默认不执行） | 保留则需 cvx |
| A-63 | `LearningCode\InitialPath.m:86` | `addpath(genpath('../ec2/bin/mex/'))` | **目录不存在**（`LearningCode\bin` 才是实际位置，已由 `:83` 的 genpath 覆盖） | 删除该行 |
| A-64 | `LearningCode\InitialPath.m:56-68` | `mex ...segmentImgOpt.cpp` 等 4 条 | 语法本身兼容；但**4 个 `.mexw64` 已存在于 `LearningCode\bin\`**，默认 `CompileFlag=false` 不会重编译 | 无需动作（若要重编，`mex -largeArrayDims` 亦可，源码已是现代 C++） |
| A-65 | `third_party\lightspeed\install_lightspeed.m:37,79,82,84,103` | `extern\lib\win32\lcc\libmwlapack.lib`、`-f lccengmatopts.bat`、`-V5` | 全部已废弃（lcc 32 位选项文件、`-V5` 移除于 R2008b） | 管线**不需要** lightspeed mex（见 §6），可跳过 |
| A-66 | `PosrEst\PoseMatchEst.m:71-72`；`MetricRecon.m:66-67`；`TestWholePostMatch.m:52-53`；`Occlu\FindOccluPair.m:59,61`；`Refinement\*.m`；等 20+ 处 | `imreadbw(...)` | 该文件在 `third_party\vlutil\toolbox\imreadbw.m`，但**文件内函数名是 `imreadgray`**（`imreadbw.m:1`），路径里同时还有 `imreadgray.m` → 名字不匹配（R2019b+ 会告警；属"能跑但脏"） | 把 `imreadbw.m:1` 改成 `function I = imreadbw(file)`，或统一改名 |
| A-67 | `PosrEst\PoseMatchEst.m:144,222`；`PosrEst\TestWholePostMatch.m:129`；`ransac\ransacmatches.m:85`；等 | `plotmatches(...)` | **函数在仓库中完全不存在**（`third_party\sift` 目录缺失）。`TestWholePostMatch.m:129` 是**无条件调用** → 精化路径必崩 | 补回 `plotmatches.m`（SIFT 工具箱）或改成 `showMatchedFeatures`/手写 `plot` |
| A-68 | `match\TrackBuilding.m:50`、`Inference\ReInference.m:118-193`、`useful\BuildVrmlMetaModel.m:68` 等 | `sparse`/`findstr`/`fgets` | `findstr` 已不推荐（仍可用）；`fgets` 已不推荐（建议 `fgetl`）；`sparse` 正常 | 低优先，改为 `strfind`/`fgetl` |
| A-69 | `refinement\OcclusionRefinement.m` 等绘图处 | `figure`/`plotmatches`/`imagesc` 系列 | 默认 `-nodisplay` 下会失败；`MetricRecon` 里的 `figure` 无 `drawnow` | 全部包在 `FlagDisp` 里（多数已有），`TestWholePostMatch.m:129` 需补 |
| A-70 | `third_party\SURF-V1.0.8\os_mapping.cpp:29,33,45`、`os_mapping.h:35-36` | `#ifdef WIN32` + `<pthread.h>` + `gettimeofday` | MSVC x64 只定义 `_WIN32` → 走 POSIX 分支，**编译失败** | 把 `WIN32` 改为 `_WIN32`，Windows 分支用 `QueryPerformanceCounter` |
| A-71 | `third_party\SURF-V1.0.8\main.cpp:35-36` | `#ifdef WIN32 → #include "surfWINDLL.h"` | **`surfWINDLL.h` 不存在** | 去掉该分支或补文件 |
| A-72 | `third_party\sba-1.3\demo\Makefile:10` | `-L/afs/cs/u/aliensun/scratch/view3/third_party/CLAPACK ... -llapack_LINUX -lblas_LINUX -lF77` | AFS 路径 + Linux 静态库名 | 改链 MKL / `libmwlapack`；同时去掉 `sba.h:27` 的 `SBA_APPEND_UNDERSCORE_SUFFIX`（否则找 `dgeqrf_` 等下划线符号） |
| A-73 | `third_party\sba-1.3\Makefile:14-16` | `ar crv` / `ranlib` | MSVC 无这些 | 用 `lib.exe` 或把 sba 源直接塞进 VS 工程 |
| A-74 | `qsubLoopMono.sh` / `qsubLoopRansac.sh` / `qsubPanaroma.sh` / `Panaroma.sh`（`Codes\` 根） | PBS `qsub`、bash | Linux 集群 | 改批处理 |

### 4.4 缺少的函数/目录（运行时必然 `Undefined function`）

| # | 缺失符号 | 被调用位置 | 磁盘上被引用的目录 |
|---|---|---|---|
| A-75 | `exifread` | `info\ExifExtractDir.m:49`（`main.m:78` 的第一步行） | — |
| A-76 | `getFnpt` | `PosrEst\PoseMatchEst.m:162`；`PosrEst\TestWholePostMatch.m:150` | 疑似 `third_party\fmatrix`（不存在） |
| A-77 | `EnsembleRansac` | `PosrEst\PoseMatchEst.m:138`；`PosrEst\TestWholePostMatch.m:125` | 同上 |
| A-78 | `fundistEnsmble` | `PosrEst\PoseMatchEst.m:134`；`PosrEst\TestWholePostMatch.m:122` | 同上 |
| A-79 | `isdegenerate` | `PosrEst\PoseMatchEst.m:135`；`PosrEst\TestWholePostMatch.m:123` | 同上 |
| A-80 | `plotmatches` | `PosrEst\TestWholePostMatch.m:129`（无条件）等 | `third_party\sift`（不存在） |
| A-81 | `normxcorr2_mex` | `Occlu\FindTarget.m:88`（`UseNormXCorr2==2` 分支；默认就是 2，见 `FlagSetup.m:57`、`FlagSetupTestPairNew.m:67`）→ 互相关匹配全断 | `third_party\normxc_cpp`（不存在）。**仓库内已有替代分支**：`FindTarget.m:83-84` 的 `UseNormXCorr2=1` → 内置 `normxcorr2`（需 Image Processing Toolbox）；`=0` → `xcorr2`。把 flag 改成 1 即可绕过 |
| A-82 | `eucsbademo`（可执行） | `BundleAdjustment\SparseBAWraper.m:96` | `third_party\sba-1.3\demo\`（只有 `.c`，无二进制） |
| A-83 | SURF `*.ln`（8 个可执行） | 所有 `surfMatch*.sh` / `surfFeature*.sh` | 只有 ELF32 Linux 版 |
| A-84 | `missing-data` 目录名拼写 | `image3dstichingSetPath.m:60` 写 `missing-dat` | 实际 `missing-data` → `ProjectionFactorization_missing_data` 的依赖可能缺 |
| A-85 | `RectifKitE` 目录 | `image3dstichingSetPath.m:79` | 实际叫 `Rectification` |
| A-86 | `plotmatches` | 35 处调用、**0 处定义**。关键无条件调用：`Refinement\MatchPointsGivenOcclusion.m:199`（在 `if defaultPara.Flag.FlagRefinementDisp` 内，而 `FlagSetup.m:52` / `FlagSetupTestPairNew.m:63` 默认 **=1**）、`PosrEst\TestWholePostMatch.m:129`（无条件） | 补 SIFT 工具箱的 `plotmatches.m`，或换 `showMatchedFeatures`；临时可把 `FlagRefinementDisp` 置 0 |
| A-87 | `plotsiftframe` | `match\dispMatchSearchRegin.m:426,435`（在 `if false` 内，潜伏） | 补文件或删块 |
| A-88 | `Local2GlobalIndices` | `match\MinCut.m:66` → 该文件整体为死代码 | 删除 |
| A-89 | `symmatch_thre.ln` | `match\surfMatch.sh:70` 调它，但 `SURF-V1.0.8\` 里只有 `symmatch.ln` | 改用 `symmatch.ln` 或重建 |
| A-90 | 所有 `.sh` 的 shebang | `match\*.sh`、`surf\*.sh` 里 `#!/bin/bash` 在**第 39 行**（前面是 38 行 license 注释）→ 内核不会用 bash 解释，落到 `sh`；脚本里却用了 `[ "$Type" == "_" ]` 这类 bash-ism | 把 shebang 移到第 1 行 |

### 4.5 静态检查类问题（函数被 `load` 进 workspace、`if` 用非标量、文件与函数名不一致）

| # | 文件:行号 | 问题 | 建议 |
|---|---|---|---|
| A-91 | `Occlu\LoadDataForFindOcclu.m:49,67,83` | `load([...])` 直接把 `model` / `ModelStatus` / `ImgInfo` 变量塞进函数 workspace（按名字匹配）。文件里缺变量就静默用上一次循环的**残留值** | `S = load(f); x = S.model;` |
| A-92 | `Occlu\LoadPoseMatch.m:70` | `if strfind(file1(i).name,ImgName1) == 1` —— `strfind` 返回 `[]` 或向量；`if [1 2]` 在 R2024a 报 "Conversion to logical from double is not possible"（在 `if false` 内，潜伏） | `startsWith(...)` |
| A-93 | `Refinement\OcclusionRefinement.m:255,278` | `load([...])` 取 `model` 后无 `isfield` 检查 → 出错或用上一轮的 `model` 渲染错图 | 显式 `isfield` |
| A-94 | `match\EffCalMatchSearchRegin.m:109` / `Inference\SingleImgReInference.m` 等 | 缺分号导致每次都打印大矩阵（`EffCalMatchSearchRegin.m:109` 打印 3×3 的 `F`）；`MatchPointsGivenOcclusion.m:52-53`、`OcclusionRefinement.m:99-100` 等打印字符串 | 补分号 |
| A-97 | **`useful\triangulation.m`（全部调用点）** | 该文件**遮蔽了 MATLAB 内置的 `triangulation` 类**（R2013a 起，`trisurf` 用的那个）。文件在前时本地版胜出，但任何 path 顺序变化都会让 `triangulation(defaultPara,R,T,x)` 变成"调用类构造器"→ `Too many input arguments`。这是最典型的"新 MATLAB 函数被旧代码遮蔽"陷阱 | 改名为 `TriangulateDepth.m`，同步 12 个调用点（`EstPose.m:90`、`PairReInference.m:73`、`PairReInferenceSepRender.m` 等） |
| A-98 | `ransac\GeneralRansac.m:44,63` | `PriorDist = ones(1,nmatches)`（**行**）× `dist`（**列**）→ 在 R2016b+ 的隐式扩展下得到 **N×N 矩阵**（R2007a 时代是维度报错，所以这个 bug 只在"新 MATLAB"下才会静默出现并污染采样分布） | `PriorDist = ones(nmatches,1);` |
| A-99 | `match\dispMatchSearchRegin.m:413-415` | `hh = [hh line(...) line(...) scatter(...) ...]` —— HG2（R2014b+）下把 `Line` 与 `Scatter` 对象拼进同一数组可能报 "Cannot concatenate … of different types" | 用 cell 收集句柄 + `cellfun(@delete,...)` |
| A-100 | `match\dispMatchSearchRegin.m:492,479` | `[obj,fig] = gcbo;` —— `gcbo` 的两输出形式属旧回调 API | `fig = gcbf; obj = gcbo;` |
| A-101 | `ransac\EstDepMatchDist.m:74,78-79` | `hist(...)` 已不推荐（改 `histogram`）；`expfit`/`exppdf` 属 **Statistics Toolbox** 且 `expfit` 已弃用 | `histogram` / `mle` |

---

## 5. Bug 清单 B：逻辑 bug

### 5.A 入口/参数级（必然崩）

| # | 文件:行号 | 问题 | 建议修复 |
|---|---|---|---|
| B-1 | `main.m:39` vs `Batch\Model.sh:177`, `ModelQuid.sh:62`, `Model1215.sh:73`, `Model1215Quad.sh:73`, `ModelEV.sh:70`, `ModelJoline.sh:70`, `ModelLaserImg.sh:74`, `ModelMcCosh.sh:70`, `Model6_10Gates.sh:131`, `LinearlyBuildModel.sh:62` | `main` 只声明 **4** 个入参，这些脚本传 **5** 个（多一个 `0`/`1`/`2`）→ `Too many input arguments` | 统一为 4 参数（第 4 个传 `defaultPara`），或给 `main` 加第 5 个可选参数并忽略 |
| B-2 | `Batch\PairModel.sh:70` | `main(Fdir, PairList, WlrName, Flag)` —— 第 4 个传的是 **`Flag`（flag 结构体）**，而 `main` 期望 `defaultPara` → 后面 `defaultPara.Flag.NewModelList` 报错 | 先 `Stiching3dParameterSetup` 再传 `defaultPara` |
| B-3 | `FlagSetup.m:39-57` | **缺 9 个 `MetricRecon` 用到的字段**：`Refinement`、`RefinementInference`、`FlagPreloadOccluDetectMatches`、`LoadStoragedSurfOccluMatches`、`FlagPreloadOccluDetectRay`、`loadStoragedPairNew`、`LoadCorrMatches`、`FlagStorageBeforePairNew`、`FlagStorageAfterPairNew`（`FlagImgInfoLoadPreStorage` 也缺）。`MetricRecon.m:104` 一读 `defaultPara.Flag.Refinement` 就 `Reference to non-existent field` | 用 `FlagSetupTestPairNew.m`，或把缺的字段补进 `FlagSetup.m` |
| B-4 | `image3dstichingSetPath.m:43`（`addpath(genpath('./'))`）vs `:74`（`addpath(genpath('../LearningCode'))`） | `addpath` 默认**前插**，所以 `LearningCode` 优先于 `image3dstiching`。于是**`FlagSetup` 解析到 `LearningCode\ObjectDetection\FlagSetup.m`**（内容只有 `Flag.RefinePersonContour`/`Flag.Disp` 两个字段！）→ `Batch\Model.sh:174` 等处的 `FlagSetup;` 得到错误结构 | 把 LearningCode 用 `addpath(...,'-end')` 追加，或把 `ObjectDetection\FlagSetup.m` 改名 |
| B-5 | `main.m:52` | `defaultPara.Wrlname = [defaultPara.Wrlname '_' Wrlname];` 每次都**累加**。`ChainListModel*.sh` 在一个 MATLAB 会话里循环多次调用 `main` → 第 2 条链的 Wrlname 变成 `Multi_Task_A_B_Task_A_B_...` | 在 `main` 开头恢复基准名（`Stiching3dParameterSetup` 的 `'Multi'`） |
| B-6 | `TestVersion\MetricRecon_v1.m:39` | 文件名 `MetricRecon_v1.m`，函数名 `MetricRecon`，且签名（8 参数）与 `MetricRecon.m` 完全不同 → 与 `MetricRecon.m` 同名冲突，且无法按文件名调用 | 重命名为 `MetricRecon_v1` 并在函数名同步；或直接删除 |
| B-7 | `LearningCode\Debug\OneShotBatchRecon.m:39` | 文件名 `OneShotBatchRecon.m`，函数名 `OneShotTest` → 名字不匹配 | 同步改名 |
| B-8 | `match\CalMatchSearchRegin_NoSurfShown.m:39` | 文件名 `CalMatchSearchRegin_NoSurfShown.m`，函数名却是 `CalMatchSearchRegin` → 与 `CalMatchSearchRegin.m` 冲突，**该"不显示 SURF 版"永远选不到** | 函数名改为 `CalMatchSearchRegin_NoSurfShown` |
| B-9 | `Refinement\OcclusionSurfMaches.m:39` vs `Refinement\OcclusionRemoveRefineMent.m:39` | **两个文件都声明 `function [] = OcclusionRemoveRefineMent(...)`**，但参数个数不同（5 vs 4）。`Batch\OccluSurfMatch.sh:61` 以**文件名** `OcclusionSurfMaches(...)` 调 5 个参数（能跑，但 MATLAB 会警告函数名/文件名不一致）；`Batch\OccluRemoveGates.sh:66` 以 `OcclusionRemoveRefineMent(...)` 调 4 个参数 → **同名两文件竞争**，谁被选中取决于 path 顺序；若选中 5 参数版则 `Too many input arguments` | `OcclusionSurfMaches.m:39` 函数名改为 `OcclusionSurfMaches` |
| B-9b | `Batch\OccluCorrMatches.sh:62`、`OccluCorrRecipicalMatch.sh:66` | 调 `OcclusionRefinement(defaultPara, WrlName, PairList, '...', 'Corrmatches')` 只给 **5** 个参数，而 `OcclusionRefinement.m:39` 声明 **6** 个（末尾 `PostFixStr`）→ 若函数内无 `nargin` 默认值则报 `Undefined variable` | 补参数或加默认值 |
| B-10 | `surf\MakeSureSurfDone.m` vs `useful\MakeSureSurfDone.m` | **同名文件两份**，实现不同（`surf\` 版用 `system('ls')`；`useful\` 版用 `dir()`+`strcmp` 循环，更可移植）。`genpath` 顺序决定用哪份，当前用 `surf\` 版（Unix 依赖） | 删掉 `surf\` 版或合并 |
| B-11 | `ExtractInfo.m` 同时存在于 `image3dstiching\` 与 `image3dstiching\info\` | 完全重复（同为 1916 字节） | 删一份 |
| B-12 | `useful\im_cr2w_cr.m` vs `LearningCode\Camera\im_cr2w_cr.m` | 同名，LearningCode 优先 | 确认用哪份 |
| B-13 | `MetricRecon.m:96-101` | `LoadPoseMatch` 返回的 `fail` **没有被检查**：若读失败（`fail>0`），代码继续用空 `Pair` 调 `PairReInferenceSepRender` → 崩 | 加 `if fail>0, return; end` |

### 5.B 数学/索引级（结果错误或崩溃）

| # | 文件:行号 | 问题 | 建议修复 |
|---|---|---|---|
| B-14 | **`Occlu\FindOccluPair.m:72`** | `ModelInfo2....FitDepth = ModelInfo2....FitDepth*GlobalScale(1);` —— 应为 `GlobalScale(2)`（对照 `:69` 用 `(1)`、`:73` 用 `(2)`）。**把第二张图的深度乘了第一张图的全局尺度** ⇒ Img2 的 3D 位置/遮挡判定整体错误 | 改成 `GlobalScale(2)` |
| B-15 | **`PosrEst\PoseMatchEst.m:76`** | `[D2 IND2] = PorjPosi2Depth(size(I2), size(ImgInfo(2)....FitDepth), f2, ImgInfo(1)....FitDepth);` —— 最后参数应为 `ImgInfo(2)` | 改 `ImgInfo(2)` |
| B-16 | **`PosrEst\PoseMatchEst.m:130`** | 同 B-15（`ImgInfo(1).Model.Depth.FitDepth`），而同文件 `:238` 是对的 → 自相矛盾 | 改 `ImgInfo(2)` |
| B-17 | **`Inference\PairReInferenceSepRender.m:97`** | `[D2 IND2] = PorjPosi2Depth(size(I2), size(ImgInfo(2)....FitDepth), Pair.Xim(3:4,:), ImgInfo(1)....FitDepth);` —— 应为 `ImgInfo(2)` | 改 `ImgInfo(2)` |
| B-18 | **`TestVersion\MainProcess.m:201-202`** | `Scale = [[DV DH];[IV IH]]`（此时 `DV/DH` 还是 **Depth1** 的尺寸）却用于 `IND2 = ReScaleInd2Sub(Scale, f2(:,matches(1,inlier)))`；且用的是 `matches(1,inlier)` 而不是 `matches(2,inlier)` → **同时**有尺度错和图像索引错 | `size(Depth2)` + `matches(2,inlier)` |
| B-19 | `TestVersion\MainProcess.m:172` | `E = defaultPara.InstrinsicK2*F*defaultPara.InstrinsicK1;` —— 本质矩阵关系是 `E = K2' F K1`（缺两个转置）。对照正确写法 `PoseMatchEst.m:163` / `TestWholePostMatch.m:151` | 加 `'` |
| B-20 | **`TestVersion\MainProcess.m:175`** | `EstPose(E, x, R(1:3,:), T(1:3), false)` —— `EstPose.m:39` 签名是 `(defaultPara, E, x, PriorDepthRatio, PriorR)`，**参数整体错位一位**（`defaultPara` 收到的是 `E`）→ 内部 `triangulation(defaultPara,...)` 崩 | 改为 `EstPose(defaultPara, E, x, [], R(1:3,:))` |
| B-21 | `TestVersion\MainProcess.m:129-130` | `[R T] = InitPoseMeas(...)` 可能返回 **空**（无 GPS/IMU，见 `InitPoseMeas.m:51-55`），随后 `T([2 5]) = 0` 把空数组扩展成 5 个零 → 空/无意义的 R,T 继续往下传 | 加 `if isempty(R) → 走无先验分支` |
| B-22 | `TestVersion\MainProcess.m:102` | `cd ../multipleImages` —— **该目录不存在**（真实目录名是 `image3dstiching`）→ `cd` 直接报错 | 改 `cd ../image3dstiching` |
| B-23 | `useful\InitPoseMeas.m:84-85` 配合 `main.m`/`MetricRecon.m` | `R = [R1_2; R2_1]`（6×3）、`T = [T2;T1]`（6×1）是**堆叠约定**。`CalMatchSearchRegin` 用 `R(1:3,:)`/`R(4:6,:)` 正确；但 `SaveModelSatus`/`BuildVrmlMetaModel` 只接受 3×3/3×1，若误传 6 行会静默产出错误 WRL | 在所有出口断言 `size(R,1)==3` |
| B-24 | `Inference\PairReInferenceSepRender.m:50` | `NumMatches = length(Pair.Xim);` —— `Pair.Xim` 是 4×N，`length` 返回 `max(4,N)`。当匹配数 N<4 时 `NumMatches=4` → `ones(1,NumMatches)` 与 `Xim` 维度不符 → 维度错误 | `size(Pair.Xim,2)` |
| B-25 | `BundleAdjustment\SparseBAWraper.m:55` | `NumObj = length(X_obj);` 同样的 `length` 误用（`X_obj` 为 3×N，N<3 时错） | `size(X_obj,2)` |
| B-26 | `useful\AddMatch2Model.m:57` | `x_calib = inv(defaultPara.InstrinsicK1)*...` —— 该函数**同时被用于 Img2**（`MetricRecon.m:274`），却固定用 `K1`。当前 `K1==K2` 所以无害，但一旦两图内参不同就出错 | 传入正确的 `InrinsicK` |
| B-27 | `useful\AddMatch2Model.m:77` | `repmat(Xim,[1 1 NumOccluMatches]) - repmat(permute(Xim,[1 3 2]),[1 NumOccluMatches 1])` 构造 **N×N×2** 数组。N 上千时内存 O(N²)（几 GB）→ 可能 OOM | 用 `pdist2` 或分块 |
| B-28 | `useful\AddMatch2Model.m:70-82` | `NumMatches` 在 `:49` 已被赋值为 `size(Xim,2)`，`:70` 又赋成 `size(Constrain.RayMatche,1)`（**同名变量覆盖**）；`dist./Error` 若 `Error` 含 0 → `Inf/NaN`；`NumDuplicate` 之和不一定等于 `Gap` | 换名 + 加 `eps` + 校验 |
| B-29 | `useful\SaveModelSatus.m:53-58` | 无脑 `ModelStatus(Ptr+1) = ImgName{2}`，**不检查 Img2 是否已在表中**。`main.m` 的 `PairList` 可任意顺序（`Model.sh:76-82` 的链就出现 `IMG_0677` 两次作为第 1/2 个）→ 表里出现重复条目；`LoadModelStatus.m:43-58` 取**第一个**匹配 → 读到过期位姿 | 先 `strcmp` 查找，存在则覆盖 |
| B-30 | `useful\LoadModelStatus.m:43-58` | 若 `ImgName` 不在 `ModelStatus` 里，循环结束 `OutPut` **从未赋值** → `Output argument "OutPut" not assigned` | 加 `else error(...)` 或默认值 |
| B-31 | `info\ExifExtractDir.m:44` | `system('mkdir Fdir/ModelStatus/')` —— 应为 `Fdir/data/ModelStatus/`（`main.m:56-58`、`SaveModelSatus.m:60`、`LoadModelStatus.m:41` 都用 `data/ModelStatus/`）→ 建了个**没人用的目录** | 改路径或删掉（`main.m` 已建） |
| B-32 | `info\ExtractGPSInfo.m:46-47` | `temp = dir([Fdir '/info/*.ubx']); fid = fopen([Fdir '/info/' temp.name]);` —— **不检查 `temp` 是否为空** → 无 `.ubx` 时 `temp.name` 报 `Reference to non-existent element` | 加 `isempty` 检查并优雅返回 |
| B-33 | `info\ExtractRotationInfo.m:44-45` | 同上，无 `info/*.txt` 时崩 | 同上 |
| B-34 | `info\ExtractRotationInfo.m:51-53` | `for i = 1:size(R,2)` —— 若 `R` 列数 > `length(ImgInfo)`，会给 `ImgInfo` **增长出空元素**；若 <，则有图缺 `.Rw` → 后续 `isfield` 判断碰运气 | 按 `min(size(R,2), length(ImgInfo))` 并报错 |
| B-35 | `info\ExtractGPSInfo.m:61-70` | `while str2num(TargetTime) > str2num(PriorTime)`：① 用 `str2num` 比时间字符串（脆弱）；② `nline(1:6)` 在 `fgetl` 返回空串/短行时**越界**；③ `inline_tmp` 可能保持 `[]`，`:72` 后 `Ptr=strfind([],',')` → `Ptr(2)` 越界 | 用 `isfield`/长度检查 + `startsWith` |
| B-36 | `info\ExtractGPSInfo.m:114` | `SumAltitude/length(ImgInfo)` —— 若某图 `GPSWorks=false`，其 `.Geo.altitude` 未赋值 → 求和报错 | 过滤有效值 |
| B-37 | `main.m:88-89`、`:97-98` | `temp = dir([Fdir '/info/*.kml']); ... temp.name` —— 无 kml 时崩（`Flag=1/2` 分支） | 加 `isempty` 检查 |
| B-38 | `main.m:123` | `if isempty(ImgA) \|\| isempty(ImgB)` —— 首次进入循环时 `ImgA/ImgB` **尚未定义** → `Undefined function or variable` | 在循环前 `ImgA=[]; ImgB=[];` |
| B-39 | `main.m:118` | `while length(ImgAddedList) <= length(ImgInfo)` —— 每轮加 2 个名字，`<=` 使循环多跑一轮（首轮 `0<=N`，末轮 `N<=N` 仍成立但 `ReadImgCount>NuPair` 会 `break`）→ 依赖 `:133` 的 `break` 才不越界 | 改 `<` 或显式计数 |
| B-40 | `match\readSurfMatches.m:103-105` | `if FlagSwitch, matches = flipud(matches); end` —— `flipud` 反转**所有行**。当 `NumCol=3`（`TestWholePostMatch.m:72` 用 3 取 UniqueRatio 列）时，第 3 行（ratio）也被换到第 1 行 → **ratio 与索引错位** | `matches = matches([2 1 3],:)` |
| B-41 | `match\readSurfMatches.m:109,119` | `fopen(surf1)` 不检查 `-1` → SURF 特征文件缺失时 `fgetl(-1)` 报错 | 检查 `f == -1` 后返回空 |
| B-42 | `match\readSurfMatches.m:111` | `features = str2num(g)+5;` —— 从文本头行"猜"特征分量数。头部内容/版本一变就整体错位（行扫描与 `fscanf(...,[features,inf])` 不匹配） | 用固定格式解析或从文件实际行数推断 |
| B-43 | `match\readSurfMatches.m:101` | `matches = matches+1;` —— 假定匹配文件是 **0-based**；若某次 `symmatch*` 输出 1-based，则整体偏移一位（**静默错**） | 用 `min(matches(:))==0` 判定后 +1 |
| B-44 | `useful\BuildDataPairImg.m:47` | `[f1, f2] = readSurf(PairImg, NewImg, Fdir, 1);` —— `readSurf.m:39` 只接受 **3** 个入参、只有 **1** 个输出 → `Too many input arguments` | `f1 = readSurf(PairImg, Fdir, 'Dense'); f2 = readSurf(NewImg, Fdir, 'Dense');` |
| B-45 | `useful\BuildDataPairImg.m:50-62` | `for i=1:length(ImgInfo)` 里靠 `hit` 计数 + `elseif hit>=2 break` 找两张图的索引；**找不到时 `ImgInfo1/ImgInfo2` 未定义** | 用 `ImgInfoIndexFromName`（已存在） |
| B-46 | `useful\BuildVrmlMetaModel.m:83` | 追加模式 `fopen(Path,'a+')` 把新 `Transform` 写在上一个 `Transform` 的 `}` **之后**（顶层并列节点），配合 `:71-72` 的 `sed` 删旧块才勉强正确；Windows 上 `sed` 失败 → **每跑一次多一份重复模型** | 用 MATLAB 解析/重建整个 meta-WRL |
| B-47 | `useful\BuildVrmlMetaModel.m:66-78` | 若 `InLinePath` 在文件里找不到，`line` 走到 EOF，什么也不删，直接追加 | 同上；并加"找不到则报错/重建" |
| B-48 | `useful\BuildVrmlMetaModel.m:63` | `fp = fopen(Path,'r')` 缺分号（打印句柄），且不检查 `-1`（首次 `FlagFirstPair=0` 而文件不存在时崩） | 补分号 + 检查 |
| B-49 | `useful\triangulation.m:49-52` | 循环里 `blkdiag(A1, Q1(:,i))` 逐步扩块 → O(N²)（N 上千时极慢） | 直接 `sparse` 三对角构造：`A1 = kron(speye(N), ...)` 或一次性 `spdiags` |
| B-50 | `useful\triangulation.m:54` | `lamda(lamda<0)=0;` 把负深度**截断为 0** 而不是标记为无效 → `:55-56` 返回 0 深度；`EstPose.m:91-92` 用 `>0` 筛时这些点被静默丢弃（尚可），但 `Pair.lamda` 里会留下 0 | 用 `NaN` 标记 |
| B-51 | `ransac\EstPose.m:88` | `for j = 1:length(RPool)` —— 若 `:78` 的 `NewZ(2)>0` 过滤把所有候选都筛掉，`RPool` **未定义** → 报错（`RPool` 也没在函数开头初始化，重入时会残留上次值） | 开头 `RPool = {};`，之后 `if isempty(RPool)` 早退 |
| B-52 | `ransac\EstPose.m:102-104` | `if ~isempty(PriorDepthRatio)` 分支**是空的**（只有注释），于是 `I` 未赋值就继续到 `:116` 的 `else` → 逻辑死路 | 删除该死分支或实现 |
| B-53 | `ransac\EstPose.m:109` | `median(cell2mat(Error(TempIND)'), 2)` —— `Error` 元素长度可能不同，`cell2mat` 可能失败 | 循环取中位数 |
| B-54 | `ransac\GeneralRansac.m:43-48` | `if nargin < 7 → PriorDist=ones(1,nmatches); s=8;` 但后续 `dist = dist.*PriorDist` 中 `dist` 是 `nmatches×1` 列向量 → 与 `1×nmatches` 行向量相乘得到**矩阵** | 统一为列向量 |
| B-55 | `useful\UniformDepthScale.m:45` | `norm((D*DepthScale - lamda).*wei, 1)` —— `wei` 形状须与 `(D*DepthScale-lamda)` 一致；调用处传 `ones(1,N)`（`PoseMatchEst.m:243`）而 `D`/`lamda` 也是 1×N，OK；但若 `lamda` 转置过就会静默广播错 | 断言尺寸 |
| B-56 | `Inference\PairReInferenceSepRender.m:103-104,107-108` | `Default.fy/fx/Ox/Oy` **又写死一遍**（第 3 处硬编码内参：`Stiching3dParameterSetup.m:56-59`、`Occlu\FindOccluPair.m:46-53`、`Inference\SingleImgReInference.m:47-54`、此处）。改内参要改 4 处 | 统一从 `defaultPara` 取 |
| B-57 | `MetricRecon.m:263` vs `Stiching3dParameterSetup.m:130` | 局部变量 `PostFixStrAfter = 'NewPair'`，而 `defaultPara.PostFixStrAfter = 'PairNew'` —— **两个字符串字母顺序不同**，同名 `_PairNew.mat`（`:129`）与 `_NewPair.mat`（`:289`）是两个文件。极易混淆（已有 `_PairNew_OccluDetect_*` 与 `_NewPair` 并存） | 统一命名 |
| B-58 | `MetricRecon.m:320-322` | `PairNew.DepthScale(1)` 作为除数；若 `DepthScale(1)==0`（`UniformDepthScale` 求解失败/约束不可行时可能返回 0）→ `Inf` | 加 `abs>eps` 校验 |
| B-59 | `MetricRecon.m:141-146` | `Mask = PointDepth./OccluDist > thre`：`OccluDist` 可为 0（射线未与 FaceSet 相交）→ `Inf > 1.1` 恒真 → 该点被判"被遮挡" | 显式处理 `OccluDist==0` |
| B-60 | `MetricRecon.m:253-258` | `Coeff = [ones(1,size(SurfMatches,2)) zeros(1,size(CorrMatches,2))]; AllMatches = [SurfMatches CorrMatches];` —— 若 `SurfMatches`/`CorrMatches` 行数不一致（4 行 vs 2 行）会拼接失败；`SurfMatches` 只在 `Flag.Refinement` 块内定义 | 统一为 4×N 并检查 |
| B-61 | `Occlu\FindOccluPair.m:92,105` | `RR(:,:,1:2)./repmat(RR(:,:,3),[1 1 2])` —— 射线 z 分量为 0 时 `Inf` | 加 `eps`/掩码 |
| B-62 | `Occlu\FindOccluPair.m:123,133` | `PlanePara(:, Sup2Para(SupEpand(IND)))` —— `SupEpand` 中 0（天空）会被当作下标 0 → 索引报错 | 先过滤 `SupEpand>0` |
| B-63 | `Occlu\FindOccluPair.m:204-221` | `if false ...` 死块里使用了 **未定义变量** `Region1`、`PoccluM1`、`Region2`、`PoccluM2`（`if true` 打开就报错） | 删除该死块 |
| B-64 | `match\CalMatchSearchRegin.m:69-70` | 由 `z2 = A·depth + T(3)` 得"相机2深度为 0"时 `depth = −T(3)/A`，但代码写 `T1_2(3)./x1_2R_z`（**缺负号**），而 `:70` 的 `(1-T1_2(3))./...` 却与"缺负号"的公式自洽 → 两处共用同一（可能错误的）符号约定 | **疑似符号错误**，需用已知 R,T 的合成数据验证 |
| B-65 | `match\CalMatchSearchRegin.m:85-88` | `:76-86` 刚把 `MaxD1/MinD1` 按"零深度约束"收紧，`:87-88` 立刻对 `mark`（=`x1_2R_z~=0`，即**几乎所有点**）**重新赋回** `D*MaxRatio / D*MinRatio` → 第 2 步的收紧被完全丢弃（注释 "Min529 new" 说明是试出来的补丁） | 删除 `:87-88`，或把它作为 `else` 分支 |
| B-66 | `match\CalMatchSearchRegin.m:150-153` | `FlagRotate=1` 分支的**边界夹取被注释掉了**（`:152-153`），而 `else` 分支（`:158,161,164,167`）有 `min(max(...,1),H/V)` → 旋转分支的 `RoughConS` 可能超出图像范围，传给出界的搜索框 | 把夹取逻辑对称地加回旋转分支 |
| B-67 | `PosrEst\TestWholePostMatch.m:129` | `figure(100); plotmatches(...)` **无条件执行**（`plotmatches` 还不存在）→ 精化路径必崩 | 包在 `Flag.FlagDisp` 里，并补 `plotmatches` |
| B-68 | `PosrEst\TestWholePostMatch.m:114-118` | `if defaultPara.Flag.StorageDataBeforeRansac → save([Fdir '/data/DataBeforeRansac.mat']);` —— `save` **不带变量名** = 保存整个 workspace（可能几百 MB） | 指定变量 |
| B-69 | `PosrEst\TestWholePostMatch.m:79-136` | `if false ... else ... end` —— `if` 分支里的 `matches = Matches;`（`Matches` 未定义）是死代码 | 清理 |
| B-70 | `PosrEst\TestWholePostMatch.m:62` | `defaultPara.MaxUniqueRatio = 100;` 覆盖 `Stiching3dParameterSetup.m:131` 的 50，且 `:75-76` 又把 `>Thre` 的置 `Inf` 而非剔除 → 这些匹配在 `PriorDist` 里成为 `Inf`（RANSAC 采样概率无穷大） | 明确语义：要么剔除，要么截断到 `MaxUniqueRatio` |
| B-71 | `PosrEst\PoseMatchEst.m:92-102` | `Vector2Ipoint(...)` 在 **`cd match` 之前**用 `[Fdir '/surf/']` 写文件（OK），但 `system('./surfMatchRConS.sh ...')` 在 `cd match` **之后**执行 —— 若中途出错，`cd ..`（`:103`）不执行，工作目录**永久残留在 `match/`** | 用 `onCleanup` 或绝对路径调外部程序 |
| B-72 | `Inference\SingleImgReInference.m:76-78` | `cell2mat(model.ConstrainOccluMatch.RayMatche(:))` —— 该 cell 按**全局图索引**存（`AddMatch2Model.m:99`），含大量空 `[]`；`cell2mat` 遇到空 cell 会因维度不一致报错 | 用 `[c{:}]`/过滤空项后 `vertcat` |
| B-73 | `Inference\SingleImgReInference.m:59` | `Default.TriCountSupThre = size(model.Constrain.RayMatche,1)*0.1;` 与 `PairReInferenceSepRender.m:114` 相同，但 `SingleImgReInference` 里可能 `Constrain.RayMatche` 为空 → `TriCountSupThre=0` → MRF 约束全失效 | 加下限 |
| B-74 | `MetricRecon.m:293,323` | Img2 的 `SingleImgReInference` 复用了 **Img1 的 `GroundLevel`**（`:293` 载入后未为 Img2 重载） | 为 Img2 单独 `LoadModelStatus(...,Img2,'GroundLevel')` |
| B-75 | `MetricRecon.m:343` | `SaveModelSatus(..., {Img1,Img2}, GroundLevel, R, T, Scale, ...)` —— 此处 `R,T,Scale` 是 **Img2** 的、`GroundLevel` 是 **Img1** 的；函数内部只把 `R,T,Scale` 写给 `ImgName{2}`（`SaveModelSatus.m:54-58`），Img1 用 `defaultPara.R/T/Scale`（`:48-50`）→ 语义上是"Img1 用初始位姿"，**但首次之后 `defaultPara.R` 一直是 `eye(3)`/`0`**，若 `ModelStatus` 已有 Img1 会走 `:43-44` 的续写分支（依赖 `ls` 判断，Windows 上必错） | 明确 Img1 位姿来源；把 `ls` 换 `isfile` |
| B-76 | `Occlu\FindOccluPair.m:39-41` | 输出名 `OcluedDist1/2`（拼写错误，应为 `OccluDist`），调用方 `MetricRecon.m:121-122` 用位置接收 `OccluDist1/2` —— 靠位置对得上才没崩 | 统一拼写 |
| B-77 | `Inference\PairReInference.m:39` | 输出名 `GlabalInfo`（拼写错误 `GlobalInfo`），且该函数**无调用者**（相关调用被注释在 `:86,88`） | 死代码，删除或修正 |
| B-78 | `TestVersion\MetricRecon_v1.m:87,90` | `AimgCameraParameters = exifread([Fdir '/jpg/' left '.jpg']);` 与 `BimgCameraParameters = exifread([Fdir '/jpg/' left '.jpg']);` —— 第二处**仍是 `left`**（应为 `right`） | 改 `right` |
| B-79 | `LearningCode\Inference\PlaneParaMRFTriangulateOneShot.m:858-859,1294-1295` | `imaegsc(...)` —— **拼写错误**（应为 `imagesc`），`PlaneParaSegmentationFlag && DisplayFlag` 时崩 | 改 `imagesc` |
| B-80 | `LearningCode\Learning\gen_predicted.m:64,68` | 载入 `Sky.mat` 的 `SkyRow` 后，`:68` 给 `Predicted.Sky` 赋的是 `GroundRow` → **天空预测用了地面模型** | 改为 `SkyRow` |
| B-81 | `ransac\GeneralRansac.m:41` + `MetricRecon.m:253` | `nmatches = size(matches,2)`，若 `matches` 为空（`[]`，0×0）则 `nmatches=0`，后续 `for i=1:0` 不执行 → `x1/x2` 未定义 → `ransacfitfundmatrix(...,x1,...)` 报错 | 加 `if isempty(matches) → fail` 早退 |
| B-82 | `PosrEst\TestWholePostMatch.m:100-110` | `matches = [matches OccluedMatches]; PriorDist((NumInitialMatches+1):end) = UniqueRatio;` —— 若 `UniqueRatio` 长度 != `size(OccluedMatches,2)`（`readSurfMatches` 的 `flipud` 问题见 B-40），赋值维度错 | 断言长度一致 |
| B-91 | **`Refinement\MatchPointsGivenOcclusion.m:182`** | `Pair2_1.T = -Pair.R*Pair.T;` —— 逆变换应为 `-Pair.R'*Pair.T`（由 `X2 = R X1 + T` 得 `X1 = R'(X2−T)`）。对照正确写法：`Occlu\FindOccluPair.m:178`、`PosrEst\TestWholePostMatch.m:157`、`Inference\PairReInferenceSepRender.m:233` 都用 `R'`。此处**漏了转置** → 反向互相关匹配的位姿错 | 改 `-Pair.R'*Pair.T`（当前被 `Flag.FlagCorrRefinement=0` 挡住，是潜伏 bug） |
| B-92 | `Refinement\MatchPointsGivenOcclusion.m:171-176` | 由 `l=F·x` 得到的极线向量，其**沿线方向**应为 `(−l₂, l₁)`，代码取的是 `[2 1]` 交换即 `(l₂, l₁)`（= 法向交换），仅在 `l₂≈0` 或接近水平时才与真实方向平行；随后 `:179-180` 把它当作"沿极线的偏移方向"使用 → **疑似方向错误**（垂直极线时偏差最大） | 改成 `[ -l(2); l(1) ]`；用合成数据验证。**疑似**，且被 `FlagCorrRefinement=0` 挡住 |
| B-93 | **`useful\EndPoint2BoxConS.m:52-57`** | `UnitVector = x1_2Max - x1_2Min;`（**2×N 矩阵**）；`Len = norm(UnitVector);` —— 矩阵的 `norm` 默认是**最大奇异值**（一个标量！），于是 `:53` `UnitVector/Len` 与 `:56-57` `Center ± UnitVector*(Len/2)*ExpandRatio` 用**同一个全局标量**去缩放**所有点** → 只有最长的那一列得到正确的 1.25× 外扩，其余列被错误缩放（短基线点的搜索框被压成极小）。该函数由 `MatchPointsGivenOcclusion.m:78,84` 以 `ExpandAlongEpipoLineFlag=1` **实际调用** → 精化路径的**活跃 bug** | `Len = sqrt(sum(UnitVector.^2,1)); UnitVector = UnitVector./repmat(Len,2,1);` 然后 `Center ± UnitVector.*repmat(Len/2*ExpandRatio,2,1)` |
| B-94 | `useful\EndPoint2BoxConS.m:96-99` | `MaskZeros = tRAN(1,:)==0` 时把 `Rc1_2`/`ConS1_2` 全置 **0**（原点 (0,0)、尺寸 0）而 `RoughConS1_2` 置 **−1**，两种"无效"标记不一致；尺寸为 0 的搜索框传给 C++ 匹配器行为未定义 | 统一用一个明确的无效标记，并在调用侧剔除 |
| B-95 | `Refinement\MatchPointsGivenOcclusion.m:60-61` | `NumSurF1 = length(f1); NumSurF2 = length(f2);` —— `readSurf` 返回 **2×N**，`length` = `max(2,N)`；当特征数 < 2 时得到 2（而非 0/1）→ 后续 `ones(1,NumSurF1)` 与 `f1` 维度不符 | `size(f1,2)` |
| B-96 | `useful\EpipoPrune.m:43` | `EpipolarThre = 0.05` 写死，**忽略** `defaultPara.ResidualThre`（调用方 `MatchPointsGivenOcclusion.m:205` 又用 `defaultPara.ResidualThre` 做二次阈值）→ 两处阈值语义不统一 | 从 `defaultPara` 取 |
| B-97 | `useful\EpipoPrune.m:57` | `EpipolarLinePara = F1'*[...]; ... ./ repmat(sqrt(sum(EpipolarLinePara(1:2,:).^2,1)),3,1)` —— 归一化在**赋值之后**做，但同一步里 `:53` 已归一化过一次；两者用的是各自的新值，逻辑正确但 `:57` 的 `ones(1,size(Xim(1:2,:),2))` 与 `:59` 混用 `size(Xim(1:2,:),2)`/`size(Xim(3:4,:),2)`（若不等长会静默广播错） | 统一 `N = size(Xim,2)` |

### 5.C 参数个数 / 未定义变量 / 函数名不一致（静态检查确认，必崩）

| # | 文件:行号 | 问题 | 建议修复 |
|---|---|---|---|
| B-98 | **`Refinement\CorrMatchPointsGivenOcclusion.m:137-138`** | `AddMatch2Model(defaultPara, defaultPara.Wrlname, lamda1, Matches(1:2,Mark), ImgInfo1, ImgScale1, `**`Img1Index, Img2Index`**`, PostFixStrAfter, Error);` —— 该函数的形参表（`:39-44`）是 `(defaultPara, Pair, GlobalScale, POriReprojM1, FieldOccluPix1, PointPix1, POriReprojM2, FieldOccluPix2, PointPix2, ImgInfo1, ImgInfo2, ImgScale1, ImgScale2, FlagEarlyStop)`，**`Img1Index` / `Img2Index` / `PostFixStrAfter` / `Img1` / `Img2` 全部未定义**。`:142` 的 `save([... Img1 '_' Img2 '_' PostFixStrAfter '.mat'])` 同样未定义。⇒ `MetricRecon.m:243` 走到这里**必然** `Undefined function or variable 'Img1Index'` | 补上 `Wrlname, Img1Index, Img2Index, PostFixStrAfter` 形参（对照 `MatchPointsGivenOcclusion.m` 的写法） |
| B-99 | **`Refinement\RedundentPlanePick.m:50-51`** | `Position3D1 = ImgInfo1.Model.PlaneParaInfo.Position3DFited = permute( ModelInfo1....*GlobalScale(1),[3 1 2]);` —— **链式赋值不是合法 MATLAB**（`A = B = expr` → "The expression to the left of the equals sign is not a valid target for an assignment"），**该文件整体无法解析**。且 `:51` 用 `ModelInfo1` 给图片 2 建点云（应 `ImgInfo2`），`:50-51` 的 `ModelInfo1` 根本不是形参 | 拆成两句；`:51` 改用 `ImgInfo2....Position3DFited` |
| B-100 | `Refinement\RedundentPlanePick.m:54-55`、`RedundentPlanePickByPlaneParameter.m:67,70,95,98` | `Ray1 = ImgInfo1.Model.PlaneParaInfo.Ray(:,:);` —— `Ray` 是 **3×V×H**，`(:,:)` 只合并前两维 → 得到 `3V×H`，只有 H 列；随后 `Ray1(:,Img1IndexTarget)` 用最大到 `V·H≈16775` 的深度图下标 → 越界 | `reshape(ImgInfo1....Ray, 3, [])` |
| B-101 | `Occlu\LoadPoseMatch.m:39,44-58` | 声明 3 个输出 `[Pair Matches, fail]`，但两个**成功**分支从不给 `fail` 赋值 → 只有文件存在时反而报 "Output argument 'fail' not assigned"（Windows 上因为 `ls` 恒失败走 `else` 分支反而"正常"） | 函数开头 `fail = 0;` |
| B-102 | `Occlu\LoadPoseMatch.m:60-91` | 无匹配分支只设了 `Pair.Xim/DepthScale/lamda`，**没设 `Pair.R` / `Pair.T`** → `FindOccluPair.m:147-150` 读 `Pair.R` 报 "Reference to non-existent field 'R'"；且 `Pair.DepthScale = zeros(0,2)`（`:86`），`LoadDataForFindOcclu.m:106` 又对它取 `DepthScale(2)/DepthScale(1)` → 越界 | 补 `Pair.R=eye(3); Pair.T=zeros(3,1);`，`DepthScale=[1 1]`，并让上层 `fail>0` 早退 |
| B-103 | `match\CalMatchSearchRegin.m:296`、`match\EffCalMatchSearchRegin.m:211` | `dispMatchSearchRegin(...)` 传 **12** 个参数，而 `dispMatchSearchRegin.m:39-42` 声明 **16 个必需**参数 → `Not enough input arguments`；且 `'Stacking'`/`'Interactive'` 落进 `MaxD1`/`MinD1` 数值槽 | 补齐 16 个（见 `CalMatchSearchRegin.m:290` 的正确写法）；`EffCalMatchSearchRegin.m:211` 里还有 `I1/I2/F/FlagRotate/tempConSConS*` **全部未定义** |
| B-104 | `ransac\RansacOnPairMatches.m:90` | `EstPose(defaultPara.InstrinsicK2'*F*defaultPara.InstrinsicK1, X)` —— 只给 **2** 个参数，而 `EstPose.m:39` 是 `(defaultPara, E, x, PriorDepthRatio, PriorR)` → `E` 落进 `defaultPara`、6×N 的 `X` 落进 `E` 被 `svd` | `EstPose(defaultPara, E, X, [], [])`（当前该文件仅被注释行调用） |
| B-105 | `ransac\EstPose.m:100,102` | 直接用 `PriorR` / `PriorDepthRatio`，**没有 `nargin` 默认值** → 省略先验且多假设存活时 `Undefined function or variable 'PriorR'` | 开头 `if nargin<5, PriorR=[]; end; if nargin<4, PriorDepthRatio=[]; end` |
| B-106 | `Inference\PairReInference.m:217` | `SaveModelSatus( defaultPara.Fdir, defaultPara.Wrlname, Img2, ...)` —— 第 1 个参数应是 `defaultPara`（函数体开头就 `defaultPara.Fdir`），第 3 个应是 **cell**（函数体用 `ImgName{2}`）→ "Dot indexing is not supported for variables of this type" | 按 `PairReInferenceSepRender.m:262` 的正确写法（该文件本身无调用者，属死代码） |
| B-107 | `Inference\PairReInference.m:150,201` | `PlaneParaMRFTriangulateOneShot(..., false, `**`0`**`, ARotation, GroundLevel)` —— 第 32 个参数是 `Scale`，传 0 会让 MRF 的重力项 `Rotation(2,1)*Scale/(y0-Translation(2))` 恒为 0；对照 `PairReInferenceSepRender.m:183` 正确传 `Scale` | 传 `Scale` |
| B-108 | `Inference\ReInference.m:39,112,134,154,161,176,186,198` | 输出 `ImgInfo` **从未赋值**（文件在 203 行处被截断）；函数体内 `Sup` / `Ray` / `SupMatched` / `RayMatched` / `ClosestDepth` / `SampledGroundRayMatched` / `SampledGroundClosestDepth` **全部未定义**（应为 `Model(1).Sup` 等） | 死代码，删除 |
| B-109 | `Inference\CalGroundLevel.m:68` | `BWrlPosition = reshape(BWrlPosition,3,`**`55`**`,[]);` —— 写死 55 行。只有深度图为 55×305 时成立，其它尺寸报 "To RESHAPE the number of elements must not change" | 用 `[Dy Dx] = size(...)`（`:51` 已有） |
| B-110 | `Inference\CalGroundLevel.m:46-47,74` | `:46-47` 把 `ImgInfo(1/2).Model.Depth.FitDepth` 乘上 `Pair.DepthScale` —— 函数只返回 `GroundLevel`，MATLAB 传值语义 ⇒ **这次缩放在函数外完全丢失**（`GroundLevel` 本身是对的，但模型没被更新）；`:74` 又用图片 1 的 `Dy,Dx` 建图片 2 的掩码 | 用局部副本；`[Dy2,Dx2]` 单独取 |
| B-111 | `Occlu\FindOccluPairSurf.m:76,83` | `[Region1 PointPix1 POriReprojM1 PocluM1] = FindOccluRegion(...)` —— 被调方声明 `[Region POriReprojM PocluM OccluDist]`，**输出顺序完全不同** → `POriReprojM1` 收到 `PocluM`、`PocluM1` 收到 `OccluDist` | 按被调方顺序接收（该文件本身无调用者） |
| B-112 | `Refinement\OcclusionMatchRefineMent.m:81-84,99-100,133-134` | 三处参数个数错误：① 向 16 输出的 `FindOccluPair` 只取 **10** 个旧名字（其后全部错位）；② `EndPoint2BoxConS(defaultPara,H,V,POriReprojM1,PocluM1)` 只给 **5** 个（声明 6 个）；③ `AddMatch2Model(...)` 只给 **9** 个（声明 10 个）→ 三处都 `Not enough input arguments`/错位 | 对照 `OcclusionRefinement.m:108,231` 与 `PairReInferenceSepRender.m` 的写法 |
| B-113 | `Refinement\OcclusionRemoveRefineMent.m:91-93`、`OcclusionSurfMaches.m:98-100` | 向 16 输出的 `FindOccluPair` 只取 **14** 个（漏了 `OccluedFaceSetIDRemained1/2`）→ 从第 8 个输出起**全部错位一位** | 补齐到 16 个 |
| B-114 | `Refinement\OcclusionSurfMaches.m:131-133,135-136` | `MatchPointsGivenOcclusion(...)` 只给 **14** 个（声明 20 个）、`RemovePlaneGivenOcclusion(...)` 只给 **11** 个（声明 15 个），且 `FaceSetPickedIND1` 被传了两次（应有一个是 `OccluedFaceSetIND1`） | 对照 `OcclusionRefinement.m:151-154,231-232` |
| B-115 | `Inference\PairReInferenceSepRender.m:114`、`Inference\SingleImgReInference.m:59` | `Default.TriCountSupThre = size(ImgInfo(1).Model.Constrain.RayMatche,1)*0.1;` —— 在**该字段被创建之前**读它（`RayMatche` 在 `:187` 才赋值）；首张图/无成对约束的模型 → `Reference to non-existent field 'RayMatche'` | `isfield` 检查 + 默认 0 |
| B-116 | `Occlu\FindTarget.m:83-89` | `if UseNormXCorr2==1 ... elseif ==0 ... elseif ==2 ...` —— **没有 `else`**；取其它值则 `res` 未定义 → `:103/113` 报 "Undefined function or variable 'res'" | 加 `else, error(...)` |
| B-117 | `Occlu\CorrolationMatch.m:164-166`、`OcclusionRefinement.m:188`、`Occlu\testScript.m:60` | 做"双向一致性"时 `CleanMatch(Matches(:,Inliers), CoeffM(1,Inliers))` **没有把 `Matches` 的行交换成 `[3 4 1 2]`** → 只是在前向子集上再跑一遍同一个判据，互检完全没生效 | `Matches([3 4 1 2], Inliers)`（`CorrMatchPointsGivenOcclusion.m:100` 与 `MetricRecon.m:256` 是正确的） |
| B-118 | `useful\Point2ImageRange.m:47,55` | `if Point(2) > ScaleImg(2)` —— `Point` 是 `[x;y]`、`ScaleImg` 是 `[Iy Ix]`（`ReScaleInd2Sub.m:43` 证明：`x(2,:)`→行、`x(1,:)`→列）。于是 **y 被夹到列数、x 被夹到行数**。该函数被活路径 `FindOccluPoint.m:93` 调用 → 每次越界重投影都夹到**错误的边界** | 交换：`Point(2)` 对 `ScaleImg(1)`、`Point(1)` 对 `ScaleImg(2)` |
| B-119 | `useful\Point2ImageRange.m:49` | `Point(1) = -N(2)/N(1) - N(2)/N(1)*Point(2);` —— 常数项应为 `-N(3)/N(1)`（`:52` 是对的），此处写成 `-N(2)/N(1)` → 结果偏移 `(N(3)-N(2))/N(1)` | 用 `NormalizedEpipolarLinePara(3)` |
| B-120 | `useful\OccluStorageScript.m:43` | `if all(CombinePara >= 0)` —— 没有检查 `OccluPointDepth > 0`（`SolveOccluPoint.m:49-50` 在退化三角形上显式返回 `OccluPointDepth = 0`），也没检查它小于目标点深度（这才叫"遮挡"）→ 相机背后的交点被当作遮挡者写入 | `if all(CombinePara(1:3) >= 0) && OccluPointDepth > 0` |
| B-121 | `match\GenMatches.m:79`、`match\DenseMatch.m:69` | `readSurfMatches(..., [Type 'Dense'], 1, 1)` 拼出 `...match_RConSDense`，但 `surfMatchRConS.sh:80` 写的是 `...match_RConSDense_<abs>_<ratio>`，且 `:74`/`:65` 传的阈值（`0.3 0.7` / `0.1 0.3`）与 `defaultPara.AbsThre/RatioThre`（0.2/0.6）不一致 → **文件名永远找不到**，永远 "Zeros matches"（`PosrEst\PoseMatchEst.m:119` 是正确写法） | `[Type 'Dense_' num2str(AbsThre) '_' num2str(RatioThre)]`，并让脚本用同一组数字 |
| B-122 | `match\GenMatches.m:82-83,99-100` | `if isempty(matches) → matches1 = matches(1,:);` —— `matches` 是 `[]`（0×0），`matches(1,:)` 越界报错 | `matches1 = []; matches2 = [];` |
| B-123 | `surf\readSurf.m:54-56` | `f = fopen(surf); g = fgetl(f);` —— **不检查 `f == -1`**；`.surfDense` 缺失时 `fgetl(-1)` 报 "Invalid file identifier"（`readSurfMatches.m:93-98` 有正确的检查） | 加 `if f==-1, f=[]; return; end` |
| B-124 | `Refinement\OccluPruning.m:50-66` | 只把被剔除的列**置零**而不删除 → 下游拿到 `(0,0)` 的退化点；且 `NumBadDepth1 = sum(~Mask1)`（元素数）与 `zeros(4,NumBadDepth1)` 的列数要求不一致，若 `Mask1` 是 2×N（`OcclusionMatchRefineMent.m:90` 就会产生）则直接维度错误 | 返回 `Region1(:,Mask1)` 等**裁剪后**的数组 |
| B-125 | `ransac\EstDepMatchDist.m:39` | 文件 `EstDepMatchDist.m` 里声明的主函数是 `EstReProjError` → 名称不一致，无法按名调用 | 改名 |
| B-126 | `match\MinCut.m:66` | 依赖不存在的 `Local2GlobalIndices` | 补文件或重写 |

### 5.D 内存 / 性能（在当前数据规模下会 OOM 或极慢）

| # | 文件:行号 | 问题 | 建议 |
|---|---|---|---|
| B-127 | **`Refinement\CleanMatch.m:45,48`** | `repmat(MatchesRaw(3:4,:),[1 1 NumTarget]) - repmat(permute(...),[1 NumTarget 1])` 与 `MatrixOFCoeff = zeros(NumTarget)` 构造 **N×N**（及 N×N×2）数组。`MetricRecon.m:255` 传入的是 `SurfMatches ∪ CorrMatches`（可达上万点）→ 单数组 ~1–2 GB，64 位 MATLAB 也可能 OOM | 改成 `pdist2` 分块，或先按网格分桶再做局部比较 |
| B-128 | `useful\AddMatch2Model.m:77` | 同样的 **N×N×2** 距离矩阵（`NumOccluMatches²×2`），用于按密度复制匹配点 | 同上 |
| B-129 | `useful\triangulation.m:49-52` | 循环里 `blkdiag` 逐步扩块 = O(N²) 拷贝，N 上千时极慢 | 一次性 `sparse` + `spdiags`/`kron` 构造 |
| B-130 | `Occlu\CorrolationMatch.m:96` + `FindTarget.m:67` | `ScaleFactors = minRatio:0.1:maxRatio`，而 `OcclusionRefinement.m:161-165`/`MatchPointsGivenOcclusion.m:47-48` 允许 `minRatio = 0.01` → 每个点在 `[0.01, 100]` 上做约 1000 次 `normxcorr2` + `imresize`；且极小 scale 会让 `imresize` 输出退化（0 像素） | 把 scale 范围夹到 `[0.5, 2]` |
| B-131 | `Occlu\PickAnchorPoint.m:44,51` | `strel('disk',20)` 作用在约 31×7 的目标块上（`CorrolationMatch.m:54`）→ SE 比块还大，形态学开闭运算退化，anchor 实际就是梯度最大点 | `strel('disk', max(2, round(min(size(I))/8)))` |
| B-140 | **`Refinement\CleanMatch.m:48-51`** | `MatrixOFCoeff = zeros(NumTarget);` 后只在与邻居距离 < 10² 的位置填相关系数；对**孤立点**（邻域内没有任何点）该列**全为 0** → `[V I] = max(MatrixOFCoeff,[],1)` 线性返回**行 1** → `I(j) = 1`。于是"被孤立的匹配"被替换成"第 1 个匹配"，`unique` 后还会把索引 1 强塞进结果 → 引入虚假匹配、丢掉真实匹配 | 用 `NaN` 或 `-Inf` 初始化，并 `max` 后剔除未命中（值仍为初值）的列；再把 `I` 改名为 `keepIdx`（当前 `I` 覆盖了虚数单位） |
| B-141 | `Refinement\CleanMatch.m:46-47` | 对同一个逻辑掩码跑了**两次** `find`（第一次拿线性下标、第二次拿行下标），`dump` 未使用 | `[r,~] = find(...)` 一次并 `sub2ind` |

### 5.E 死代码 / 明确被绕过的重要逻辑

| # | 位置 | 说明 |
|---|---|---|
| B-132 | `PosrEst\TestWholePostMatch.m:170` | `if false % Min Modified for not pruning using BundleAdjustment` —— **BA 剔除离群点这一段被永久关闭**（`:176-201` 全是死代码）。也就是说精化路径里 BA 只做位姿精化，不再剔点（与 `PoseMatchEst.m:188-220` 的行为**不一致**） |
| B-133 | `PosrEst\PoseMatchEst.m:245-248`、`TestWholePostMatch.m:235-239` | `DepthScale` 合理性检查（>20 或 <0.05 判失败）被注释掉 → 尺度爆炸的坏匹配继续流下去 |
| B-134 | `TestVersion\MainProcess.m:206` | `if false` —— 后面 YALMIP 定尺度的一整支（`:207-233`）永不执行，永远走 `:234-241` 的 `median(D_modified./D)` 近似 |
| B-135 | `Occlu\FindOccluPair.m:204` | `if false %defaultPara.Flag.FindOcclu` —— 遮挡调试显示被关，但块内引用未定义变量（见 B-63） |
| B-136 | `main.m:137` | `defaultPara.LastImgFlag` 只在 `main.m:137` 设置，其它地方只读 → "最后一张图"的差异化渲染策略没有落地 |
| B-137 | `match\TrackBuilding.m`、`match\GenMatchList.m`、`match\Track2Match.m` | "多视图特征轨迹"路线（**本该是真正多视图重建的核心**）**完全没接入主管线**，只在 `developmentTool\EvaluateMatchesTracks.m:65-66` 被调用 |
| B-138 | `Inference\ReInference.m`、`Inference\PairReInference.m`、`Inference\MergeExtraPlane.m`、`match\EffCalMatchSearchRegin.m`、`Refinement\OcclusionSurfMaches.m`、`Refinement\OcclusionMatchRefineMent.m`、`Refinement\OcclusionRemoveRefineMent.m`、`match\DenseMatch.m`、`match\GenMatches.m`、`match\MatchByPairList.m`、`match\MinCut.m`、`Occlu\FindOccluPairSurf.m`、`Occlu\FindOccluRegion.m`、`Occlu\SearchCorrMatchEpipoarLine.m`、`Occlu\ClosetOcclusion.m`、`Occlu\diffCorr.m`、`ransac\Dist2EpipolarLine.m`、`ransac\RansacOnPairMatches.m` | 全部为**死代码/被取代**（详见 §5.F 清单）。其中 `MergeExtraPlane.m` 只有函数头没有函数体；`diffCorr.m` 引用未定义的 `ind1..ind4` | 
| B-139 | `Inference\PairReInferenceSepRender.m:174`/`SingleImgReInference.m:93` 的 `if true` 包裹 | 用 `if true` / `if false` 注释掉代码的做法遍布全库（`grep` 到 30+ 处），使"当前到底跑哪条分支"无法从 flag 判断 | 统一改用真正的 `Flag.*` 开关 |

### 5.F 死代码 / 被取代文件清单（静态可达性分析）

| 文件 | 不可达原因 |
|---|---|
| `Inference\ReInference.m` | 在 203 行被截断、输出 `ImgInfo` 从未赋值；唯一调用点在 `PairReInference.m:86,88` 被注释 |
| `Inference\PairReInference.m` | 无调用者（`MetricRecon.m:100` 用的是 `PairReInferenceSepRender`） |
| `Inference\MergeExtraPlane.m` | 只有函数头 + 3 行注释，无函数体；无调用者 |
| `match\EffCalMatchSearchRegin.m`（及仅它能到的 `EndPointsFromF.m`、`Points2SqareConstrain.m`） | 无调用者；且 `:211` 有 5 个未定义变量，一跑就崩 |
| `match\GenMatches.m` → `MatchByPairList.m` | `MatchByPairList` 无调用者（`Batch\Match.sh:158` 只调 `MatchByPairList`，而该脚本是单阶段调试用） → 整条链在主链上不可达 |
| `match\DenseMatch.m`、`match\GenMatchList.m`、`match\Matches2ViewpointTransform.m`+`GenThetaFromPsi.m`、`match\MinCut.m`、`match\displaySurfMatches.m` | 均无（活）调用者 |
| `match\CalMatchSearchRegin_NoSurfShown.m` | 与 `CalMatchSearchRegin.m` 仅差 `:293` 的 `'h'→'v'`，却重声明同名函数 → 永远选不到 |
| `Occlu\FindOccluPairSurf.m`、`Occlu\FindOccluRegion.m`、`Occlu\SearchCorrMatchEpipoarLine.m`、`Occlu\ClosetOcclusion.m`、`Occlu\diffCorr.m`、`Occlu\data\*.m` | 无（活）调用者；`FindOccluRegion` 只被 `FindOccluPairSurf` 调，而后者又是死代码 |
| `ransac\Dist2EpipolarLine.m` | 无调用者 |
| `ransac\RansacOnPairMatches.m`（及 `EstDepMatchDist.m`、`RemoveOutlier.m`、`RansacNonlinearReFinement.m`、`ThreeDPoints.m`） | `RansacOnPairMatches` 只在 `TestVersion\MetricRecon_v1.m:225` 被注释调用；`RansacNonlinearReFinement` 只在 `TestVersion\MainProcess.m:167` 被注释 |
| `ransac\Triangulate.m` | 只被 `TestVersion\MainProcess.m:212` 用；且文件末尾 `return;edit Triangulate[` 会让每次调用都拉出编辑器 |
| `Refinement\RedundentPlanePick_beforeJuly.m`、`MovePlaneGivenOcclusion.m`、`OccluPruning.m`（仅 `OcclusionMatchRefineMent` 可达）、`OcclusionSurfMaches.m`（`if false` 关掉全部动作） | 见各条 |
| `match\surfMatchConS.sh`、`match\NewsurfMatchRConS.sh`、`surf\surfFeature.sh` | 无调用点（被 `surfMatchRConS.sh` / `surfFeature_thre.sh` 取代） |

---

## 6. 编译依赖（mex / C 文件）与 `.mexw64` 现状

### 6.1 已有的 `.mexw64`（4 个，全部 64 位现代 MSVC 构建）

| 路径 | 大小 | 依赖 | 用途 |
|---|---|---|---|
| `LearningCode\bin\segmentImgOpt.mexw64` | 39,424 | `libmex/libmx` + VCRUNTIME140 + UCRT | 超像素分割（`gen_Sup_efficient` / `PlaneParaMRFTriangulateOneShot:855`） |
| `LearningCode\bin\SparseAverageSample2DOptimized.mexw64` | 12,800 | 同上 | 纹理特征快速平均（`AbsFeatureGenMex_MemoryEfficient`） |
| `LearningCode\bin\SupRayAlign.mexw64` | 19,968 | 同上 | 超像素-射线对齐（`RunCompleteMRF_efficient`） |
| `LearningCode\bin\WrlFacestHroiReduce.mexw64` | 19,456 | 同上 | 面片缩减 + 写 `.wrl`（**多图管线每步渲染都用**） |

> 这 4 个正是 `LearningCode\InitialPath.m:56,60,64,68` 会 `mex` 的 4 个，**当前 `CompileFlag=false` 所以不会重编译，且产物已存在**。
> 注意：`Codes\.gitignore` 忽略了 `*.mexw64` 与 `LearningCode/bin/`，所以它们是"本机编译产物"，不在版本库里。

### 6.2 缺失的编译产物

| 需要的二进制 | 类型 | 状态 | 阻塞点 |
|---|---|---|---|
| `surf`（`surf.ln`） | 独立 exe（SURF 特征提取） | ❌ 只有 ELF32 Linux | `SURF-V1.0.8\os_mapping.cpp:29 #ifdef WIN32`（MSVC x64 只有 `_WIN32`）→ 走了 `<pthread.h>`/`gettimeofday` 分支；若强定义 `WIN32` 则 `main.cpp:35` 又要一个**不存在的** `surfWINDLL.h` |
| `symmatchRConS_thre` / `symmatchConS` / `symmatch` / `symDenseMatch` / `match` / `OcluMatchRConS_thre` | 独立 exe | ❌ 同上 | 同上（`Makefile:32-50` 是 gcc `-march=pentium4 -static libSurf.a`） |
| `eucsbademo` | 独立 exe（SBA） | ❌ 没有二进制，只有 `.c` | `sba-1.3\demo\Makefile:10` 写死 `/afs/.../CLAPACK` + `-llapack_LINUX`；`sba.h:27` 的 `SBA_APPEND_UNDERSCORE_SUFFIX` 与 MSVC/MKL 符号不匹配；`libsba.a` 也不存在 |
| `normxcorr2_mex` | mex | ❌ **源码都没有** | `image3dstichingSetPath.m:82` 引用的 `third_party\normxc_cpp` 目录不存在 |
| `getFnpt` / `EnsembleRansac` / `fundistEnsmble` / `isdegenerate` | 普通 `.m` | ❌ **源码没有** | 推测原在 `third_party\fmatrix`（不存在） |
| `exifread` | 普通 `.m` | ❌ 没有 | — |
| `plotmatches` | 普通 `.m` | ❌ 没有 | 原在 `third_party\sift`（不存在） |
| lightspeed mex（`binsum` 等 8 个） | mex | ❌ 只有 32 位 Linux `.mexglx` | **管线并未调用**（`grep` 无匹配），可忽略 |
| `torr` 的 `patch_match` 等 | mex | ⚠ 只有 **32 位 Windows DLL** | 仅 `RansacNonlinearReFinement` 用，而它的唯一调用点被注释（`MainProcess.m:167`）→ 可忽略 |
| `vgg_detn.dll` | DLL | ⚠ 32 位 Windows | 无任何调用者 → 可忽略 |

### 6.3 C/C++ 源码盘点（329 个源/头文件，只有 5 处与管线相关）

| 目录 | 文件数 | 与多图管线的关系 |
|---|---|---|
| `third_party\SURF-V1.0.8\`（+`_Original`） | 18 (+12) | ★ 必需：`main.cpp`(=surf)、`symmatchRConS_thre.cpp`、`OcluMatchRConS_thre.cpp`、`symDenseMatch.cpp`、`imload.cpp`、`os_mapping.cpp` |
| `third_party\sba-1.3\` | 12 | ★ 必需：`demo\eucsbademo.c` + `sba_levmar.c` 等 5 个库源 |
| `LearningCode\{Features,Inference,Rendering}\` | 4 | ★ 必需（4 个 mex，**已编译**） |
| `third_party\Superpixels\SourceCode\segment\` | 12 | ★ 必需（`segmentImgOpt.cpp`，**已编译**） |
| `LearningCode\Debug\COneShot3dEfficient.cpp` + `COneShot3d.h` | 2 | MATLAB Compiler（`mcc`）自动生成的包装，**不能**用 `mex` 构建；当前未使用（`OneShot3dEfficient` 走 `.m` 版） |
| `LearningCode\Inference\NativeSigmoidLogBarrierSolver.cpp` | 1 | **死代码**，`Codes` 下无任何引用、无构建指令 |
| `third_party\lightspeed\`（24）+ `vlutil\toolbox\*.mex.c`（8） | 32 | 管线**未调用**（grep 0 命中）；只有 32 位 Linux `.mexglx`，无需在 Windows 编译 |
| `third_party\torr\` | 4 | 只有 x86(32) Windows DLL；唯一调用链 `RansacNonlinearReFinement` 的入口被注释 → 可忽略 |
| `third_party\ann_1.1.1\`（30）、`BlueCCal\`（8）、`Rectification\`（8）、`vrippack-0.31\`（85） | 131 | 与本管线无关（`ann` 只有 `MS_Win32\Makefile` 清理目标；`Rectification\Makefile:7` 也写死 `/afs/` CLAPACK） |

> 好消息：4 个必需的 mex 源码是现代 C++（`mxArrayToString` / `mxGetDimensions` / `mwSize` / `mxCreateNumericArray`，无 POSIX 调用），
> 全树 **没有** `-largeArrayDims` 或 `char16_t` 的兼容问题（grep 0 命中），而且这 4 个产物已经存在。

### 6.4 结论：要做的最小工作量清单

1. **4 个 LearningCode mex 已就绪** → 单目深度推断这一半可跑（只要 `ParaFolder` 指对、`exifread` 补上）。
2. 必须自己造 **SURF 的 Windows 可执行文件**（或把 `CalMatchSearchRegin`+匹配改写为纯 MATLAB `matchFeatures`）——这是最大的工作量。
3. 必须自己造 **`eucsbademo.exe`**（改 LAPACK 链接 + 去掉下划线宏），或把两视图 BA 换成 MATLAB `lsqnonlin`/`bundleAdjustment`。
4. 必须补齐 **6 个缺失的 `.m` 函数**（`getFnpt`/`EnsembleRansac`/`fundistEnsmble`/`isdegenerate`/`plotmatches`/`exifread`），或改写调用点。
5. **SeDuMi 缺失 + 旧 YALMIP API** → `UniformDepthScale` 是必走路径，建议直接换成解析/`fminbnd` 实现（该问题只是一维 L1 拟合，`median(lamda./D)` 就是近似解）。

---

## 7. 建议的修复优先级（如果目标是"让它在 R2024a/Windows 上跑起来"）

| 优先级 | 动作 | 涉及文件 |
|---|---|---|
| P0 | 把 `system('ls X')` 全部换成 `isfile(X)`；`mkdir` 换 `mkdir()`；`cp`→`copyfile`；`sed`→MATLAB 文本处理 | `main.m`、`MetricRecon.m`、`SingleModelInfo.m`、`SaveModelSatus.m`、`LoadPoseMatch.m`、`PoseMatchEst.m`、`ExifExtractDir.m`、`BuildVrmlMetaModel.m`、`MakeSureSurfDone.m`、`LoadDataForFindOcclu.m` |
| P0 | 删掉 `FindOccluPair.m:175,200` 的 `save /afs/...` | `Occlu\FindOccluPair.m` |
| P0 | 修 `main()` 参数个数（10 个脚本）、`FlagSetup` 字段缺失、`FlagSetup` 名字被 LearningCode 抢占（`addpath` 改 `-end` 或重命名 `LearningCode\ObjectDetection\FlagSetup.m`） | `Batch\*.sh`、`FlagSetup.m`、`image3dstichingSetPath.m` |
| P0 | 补 `plotmatches`（35 处调用 0 处定义），或把 `Flag.FlagRefinementDisp` 置 0 | 新增 `.m` 或改 `FlagSetup.m:52` |
| P0 | 补 `exifread`、`getFnpt`、`EnsembleRansac`、`fundistEnsmble`、`isdegenerate` | 新增 `.m` 或改写调用点 |
| P0 | `ParaFolder` 指向 `E:\Make3D\matlab\Parameters\` | `Stiching3dParameterSetup.m:69` |
| P0 | 修 `CorrMatchPointsGivenOcclusion.m:137-138` 的 5 个未定义变量（补形参） | `Refinement\CorrMatchPointsGivenOcclusion.m` |
| P0 | 修 `RedundentPlanePick.m:50-51` 的链式赋值（文件无法解析） | `Refinement\RedundentPlanePick.m` |
| P1 | 修 §5.B 的索引 bug（B-14…B-18、B-24、B-25）：`ImgInfo(2)` / `Depth2` / `size(...,2)` | `FindOccluPair.m`、`PoseMatchEst.m`、`PairReInferenceSepRender.m`、`GenMatches.m`、`DenseMatch.m`、`SparseBAWraper.m`、`MatchPointsGivenOcclusion.m` |
| P1 | 修 `surf\surfFeature_thre.sh:72` 的 `../` 层数；删 `surfFeatureDir.sh:70-72` 的 `~` 行；修 `readSurf.m` / `readSurfMatches.m` 的 `fopen` 检查与 `flipud` | `surf\*.sh`、`surf\readSurf.m`、`match\readSurfMatches.m` |
| P1 | `UniformDepthScale` 去掉 YALMIP（`median(lamda./D)` 或 `fminbnd`）；或装 SeDuMi + 迁移到新 YALMIP API | `useful\UniformDepthScale.m`、`Stiching3dParameterSetup.m:95` |
| P1 | 把本地 `useful\triangulation.m` 改名（它**遮蔽了 MATLAB 内置的 `triangulation` 类**），并同步 12 个调用点 | `useful\triangulation.m` |
| P1 | 编译 SURF exe（`WIN32`→`_WIN32`、处理/删除 `surfWINDLL.h`、用 CMake/VS 工程） | `third_party\SURF-V1.0.8\*` |
| P1 | 编译 `eucsbademo.exe`（去掉 `SBA_APPEND_UNDERSCORE_SUFFIX`、链 MKL、`ar`→`lib.exe`） | `third_party\sba-1.3\*` |
| P2 | 修 `SaveModelSatus`/`LoadModelStatus` 的重复条目与未赋值；`CalMatchSearchRegin` 边界夹取与 `MaxD` 覆盖顺序；`EndPoint2BoxConS.m:52` 的 `norm` 标量化 | 对应文件 |
| P2 | 统一 `'PairNew'` vs `'NewPair'` 命名；删重复文件（`MakeSureSurfDone`×2、`ExtractInfo`×2）；修文件名/函数名不一致的 7 个文件（见 §5.A B-6…B-12 与 §5.C） | — |
| P2 | `CleanMatch` / `AddMatch2Model` / `triangulation` 的内存与复杂度 | — |
| P3 | 清理死代码块（30+ 处 `if false` / `if true`、未定义变量的调试块）与 §5.F 的死文件 | — |

---

## 附录 A：一次成对重建的最小可运行子集（理解用）

若只想理解算法而不跑 C++，可只用这条链（`developmentTool\TestScript.m` 的做法）：

```
image3dstichingSetPath
FlagSetupTestPairNew;            % 或修正后的 FlagSetup
Stiching3dParameterSetup;
Fdir = '<数据集>';
main(Fdir, {'IMG_A','IMG_B'}, 'Test', defaultPara);
```

它必备的外部输入：`Fdir/jpg/*.jpg`、`Fdir/pgm/*.pgm`、`Fdir/surf/*.surf(Dense)`、`Fdir/info/*.txt`（IMU），
必备的外部程序：SURF 的 `symmatchRConS_thre`、`eucsbademo`，
必备的 `.mat`：`E:\Make3D\matlab\Parameters\*.mat`（单目模型）。

## 附录 B：本次核查中确认的"存在/不存在"速查

| 项 | 结论 |
|---|---|
| `.mexw64` 总数 | **4**（`LearningCode\bin\`），无其它 |
| `.mexa64` | **0** |
| `.mexglx` | **16**（`vlutil\mex\` 8 个 + `BlueCCal\...\Ransac\` 8 个），32 位 Linux，不可用 |
| SURF 可执行 | 8 个 `.ln`（`surf` / `match` / `symmatch` / `symmatchConS` / `symmatchRConS` / `symmatchRConS_thre` / `symDenseMatch` / `OcluMatchRConS_thre`），均为 **ELF32 Linux**（magic `7F 45 4C 46 01`） |
| `symmatch_thre.ln` | **不存在**（`match\surfMatch.sh:70` 却调它） |
| `eucsbademo` | **不存在**（只有 `.c` + Makefile） |
| `exifread.m` | **不存在** |
| `getFnpt.m` / `EnsembleRansac.m` / `fundistEnsmble.m` / `isdegenerate.m` / `plotmatches.m` | **均不存在** |
| `plotsiftframe.m` / `Local2GlobalIndices.m` / `normxcorr2_mex` | **均不存在**（前者 2 个只在死代码里用） |
| `third_party\fmatrix` / `normxc_cpp` / `sift` / `RectifKitE` / `opt\SeDuMi_1_1R3` / `opt\cvx` / `ec2` | **均不存在**（但被 `addpath` 引用） |
| `third_party\opt\yalmip` | 存在（**2007 年版**，根目录有 `solvesdp.m`，属旧 API） |
| `third_party\missing-data` | 存在；但 `image3dstichingSetPath.m:60` 写的是 `missing-dat`（拼错） |
| `E:\Make3D\matlab\Parameters\` | 存在且完整（19 个 `.mat`：`Depth/Var/Ground/Sky/FeaMax/SFeaMax` + `GrndSkyTheta_Train400_WeiBatNu1..11`） |
| 学习模型 | **纯 `.mat` 系数矩阵**，无 libsvm / `.svm` / `svm-predict` 依赖 |
| `image3dstiching` 下 `.m` 文件数 | 152 |
| C/C++ 源文件总数（`matlab\Codes`） | 329（其中与管线相关的只有 5 处：SURF / sba / 4 个 LearningCode mex / segmentImgOpt） |
