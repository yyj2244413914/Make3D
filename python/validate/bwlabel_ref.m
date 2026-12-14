% 输出 bwlabel(4连通) 参考值
fid = fopen('E:\Make3D\python\validate\bwlabel_ref.txt', 'w');
m = [1 1 0 1 0;
     0 1 0 1 1;
     1 0 0 0 1;
     1 1 0 1 0;
     0 0 1 1 1];
[L, num] = bwlabel(m, 4);
fprintf(fid, 'num=%d\n', num);
for r = 1:size(L,1)
    fprintf(fid, '%d %d %d %d %d\n', L(r,:));
end
fclose(fid);
fprintf('BWLABEL DONE\n');
