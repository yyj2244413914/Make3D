% 隔离验证：1) imresize(MedSup) 下采样；2) SparseAverageSample2DOptimized 窗口均值
cd('E:\Make3D\matlab\Codes\LearningCode');
addpath('E:\Make3D\matlab\Codes\LearningCode\bin');

S = load('E:\Make3D\python\validate\matlab_pred.mat', 'MedSup');
MedSup = S.MedSup;
SupDown = imresize(MedSup, [55 305], 'nearest');  % premerge 之前的下采样

% 窗口均值 mex 测试：60x80 随机矩阵，30x37 窗口，9 个采样点（含边界）
rng(42);
A = rand(60, 80);
Y = [1 5 30 55 60 2 15 40 58]';
X = [1 10 40 80 70 3 20 60 78]';
SampleP = [Y X];
mask = ones(size(A));
Out = SparseAverageSample2DOptimized(A, 30, 37, SampleP, mask);

save('E:\Make3D\python\validate\window_ref.mat', 'A', 'Y', 'X', 'Out', 'SupDown');
fprintf('WINDOW REF DONE\n');
