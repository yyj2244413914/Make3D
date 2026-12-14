% 对固定小图计算 calculateFilterBanks_old，保存到 .mat 供对比
cd('E:\Make3D\matlab\Codes\LearningCode');
addpath(genpath('E:\Make3D\matlab\Codes\LearningCode\Features'));
img = uint8(reshape(mod((1:32*32*3), 256), [32 32 3]));
H = calculateFilterBanks_old(img);
save('E:\Make3D\python\validate\filter_ref.mat', 'H', 'img');
fprintf('FILTER REF DONE %d %d %d\n', size(H,1), size(H,2), size(H,3));
