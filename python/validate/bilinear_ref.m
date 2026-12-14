% 输出 bilinear 放大参考
img = imread('E:\Make3D\Assets\pic1.png');
if size(img,3) > 3, img = img(:,:,1:3); end
img1 = imresize(img, [1704 2272], 'bilinear');
img1n = imresize(img, [1704 2272], 'nearest');
save('E:\Make3D\python\validate\bilinear_ref.mat', 'img', 'img1', 'img1n');
fprintf('BILINEAR REF DONE\n');
