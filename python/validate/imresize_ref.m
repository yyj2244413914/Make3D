% 输出 MATLAB imresize 参考值，供 Python 校准
fid = fopen('E:\Make3D\python\validate\imresize_ref.txt', 'w');

a = [1 2 3 4];
fprintf(fid, 'nearest_4to2: '); fprintf(fid, '%d ', imresize(a, [1 2], 'nearest')); fprintf(fid, '\n');
fprintf(fid, 'nearest_4to8: '); fprintf(fid, '%d ', imresize(a, [1 8], 'nearest')); fprintf(fid, '\n');
b = [10 20 30 40 50 60];
fprintf(fid, 'nearest_6to3: '); fprintf(fid, '%d ', imresize(b, [1 3], 'nearest')); fprintf(fid, '\n');
c = [1 2 3 4 5 6 7 8 9 10];
fprintf(fid, 'nearest_10to3: '); fprintf(fid, '%d ', imresize(c, [1 3], 'nearest')); fprintf(fid, '\n');
fprintf(fid, 'nearest_10to4: '); fprintf(fid, '%d ', imresize(c, [1 4], 'nearest')); fprintf(fid, '\n');

m = [1 2 3; 4 5 6; 7 8 9];
fprintf(fid, 'bilinear_3x3_to2x2:\n');
d = imresize(m, [2 2], 'bilinear');
fprintf(fid, '%.6f ', d'); fprintf(fid, '\n');
fprintf(fid, 'bilinear_3x3_to4x4_row1: ');
d2 = imresize(m, [4 4], 'bilinear');
fprintf(fid, '%.6f ', d2(1, :)); fprintf(fid, '\n');
fprintf(fid, 'bilinear_3x3_to4x4_col1: ');
fprintf(fid, '%.6f ', d2(:, 1)); fprintf(fid, '\n');
fclose(fid);
fprintf('REF DONE\n');
