% 输出 strel 结构元的精确 nhood
fid = fopen('E:\Make3D\python\validate\strel_ref.txt', 'w');
for r = [3 5]
    se = strel('octagon', r);
    n = se.Neighborhood;
    fprintf(fid, 'OCTAGON %d:\n', r);
    for i = 1:size(n,1)
        fprintf(fid, '%s\n', strrep(num2str(double(n(i,:))), '  ', ' '));
    end
    se = strel('disk', r);
    n = se.Neighborhood;
    fprintf(fid, 'DISK %d:\n', r);
    for i = 1:size(n,1)
        fprintf(fid, '%s\n', strrep(num2str(double(n(i,:))), '  ', ' '));
    end
end
fclose(fid);
fprintf('STREL DONE\n');
