% map_dump.m —— 导出 imresize nearest 的完整索引映射
x = 1:1706; y = imresize(x, [1 904], 'nearest');
x2 = 1:1280; y2 = imresize(x2, [1 1204], 'nearest');
save('E:/一些论文/Make3D/python/output/mrf_test/mat_map.mat', 'y', 'y2');
disp('MAP_DUMP_DONE');
