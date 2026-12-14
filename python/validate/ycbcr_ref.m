% 输出 rgb2ycbcr 参考值
img = uint8(reshape(mod((1:32*32*3), 256), [32 32 3]));
yc = rgb2ycbcr(img);
save('E:\Make3D\python\validate\ycbcr_ref.mat', 'yc', 'img');
fprintf('YCBCR DONE\n');
fprintf('pixel(1,1): %.6f %.6f %.6f\n', yc(1,1,1), yc(1,1,2), yc(1,1,3));
fprintf('pixel(2,1): %.6f %.6f %.6f\n', yc(2,1,1), yc(2,1,2), yc(2,1,3));
fprintf('range Y %.4f Cb %.4f Cr %.4f\n', min(yc(:,:,1),[],'all'), min(yc(:,:,2),[],'all'), min(yc(:,:,3),[],'all'));
