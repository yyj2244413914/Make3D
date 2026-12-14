% 输出 scale-2 的 H2（含图像缩放链）供对比
cd('E:\Make3D\matlab\Codes\LearningCode');
addpath(genpath('E:\Make3D\matlab\Codes\LearningCode\Features'));

img = imread('E:\Make3D\Assets\pic1.png');
if size(img,3) > 3, img = img(:,:,1:3); end
img = imresize(img, [1704 2272], 'bilinear');
img2 = imresize(img, [568 757], 'nearest');
H2 = calculateFilterBanks_old(img2);
% 网格采样点
DGSX = 757/305; DGSY = 568/55;
[Xg, Yg] = meshgrid(ceil((1/2)*DGSX:DGSX:757), ceil((1/2)*DGSY:DGSY:568));
save('E:\Make3D\python\validate\scale2_ref.mat', 'H2', 'Xg', 'Yg', 'img2');
fprintf('SCALE2 REF DONE %d %d\n', size(H2,1), size(H2,2));
