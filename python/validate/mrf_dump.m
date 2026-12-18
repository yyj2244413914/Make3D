% mrf_dump.m —— 跑官方单图管线并保存全部 MRF 中间量（用于与 Python 逐阶段比对）。
% 用法（cmd）：
%   "D:\MatLab\bin\matlab.exe" -batch "run('E:\一些论文\Make3D\python\validate\mrf_dump.m')"
%
% 输出：
%   matlab/out/test1_mrf.wrl / .jpg      最终 3D 模型（FitDepth）
%   matlab/Codes/LearningCode/scratch/test1_IM.mat     FeatureSup, TextureFeature, Sup, TextSup
%   matlab/Codes/LearningCode/scratch/test1_BInf.mat   Sup, SupOri, MedSup, Predicted, maskg, maskSky
%   matlab/Codes/LearningCode/scratch/test1_AInfnew.mat FitDepth, depthMap, Ray, RayOri,
%                                                     SupNeighborTable, MultiScaleSupTable, ...
root = 'E:\一些论文\Make3D\matlab\Codes';
addpath(genpath(fullfile(root, 'LearningCode')));
addpath(genpath(fullfile(root, 'third_party')));
addpath(genpath(fullfile(root, 'bin', 'mex')));
outdir = 'E:\一些论文\Make3D\matlab\out';
scratch = fullfile(root, 'LearningCode', 'scratch');
if ~exist(outdir, 'dir'), mkdir(outdir); end
if ~exist(scratch, 'dir'), mkdir(scratch); end
cd(fullfile(root, 'LearningCode'));

Flag.IntermediateStorage = 1;   % 保存 _IM.mat（TextSup 等）
Flag.AfterInferenceStorage = 1; % 保存 _AInfnew.mat（FitDepth/Ray/MultiScaleSupTable 等）
Flag.BeforeInferenceStorage = 1;% 保存 _BInf.mat（Sup/SupOri/MedSup/Predicted）
Flag.DisplayFlag = 0;
Flag.FeaturesOnly = 0;
Flag.NormalizeFlag = 1;
Flag.NonInference = 0;

img = 'E:/一些论文/Make3D/python/input/test1.jpg';
OneShot3dEfficient(img, [outdir '/'], 'mrf', './scratch', '../../Parameters/', Flag);
disp('MRF_DUMP_DONE');
