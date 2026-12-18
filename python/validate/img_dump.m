% img_dump.m —— 导出 MATLAB imread 的原图，与 PIL 解码比对
img = imread('E:/一些论文/Make3D/python/input/test1.jpg');
save('E:/一些论文/Make3D/python/output/mrf_test/mat_img.mat', 'img');
disp('IMG_DUMP_DONE');
