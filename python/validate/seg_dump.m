% seg_dump.m —— 导出 mex 原始分割输出与缩放图，用于与 skimage 比对
root = 'E:\一些论文\Make3D\matlab\Codes';
addpath(genpath(fullfile(root, 'LearningCode')));
addpath(genpath(fullfile(root, 'third_party')));
addpath(genpath(fullfile(root, 'bin', 'mex')));
img = imread('E:/一些论文/Make3D/python/input/test1.jpg');
imgr = imresize(img, [904 1204], 'nearest');
a = segmentImgOpt(0.4, 80, 80, imgr, 'E:/一些论文/Make3D/matlab/out/x.ppm', 0) + 1;
a = a(3:end-2, 3:end-2);
save('E:/一些论文/Make3D/python/output/mrf_test/mat_seg.mat', 'a', 'imgr');
disp('SEG_DUMP_DONE');
