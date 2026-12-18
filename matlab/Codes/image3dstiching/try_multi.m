% Windows MATLAB 多图重建试跑脚本（已适配 R2024a + Win64 原生工具链）
% 用法（PowerShell）:
%   D:\MatLab\bin\matlab.exe -batch "run('e:\一些论文\Make3D\matlab\Codes\image3dstiching\try_multi.m')"

rootDir = fileparts(mfilename('fullpath'));
cd(rootDir);

image3dstichingSetPath;

% 准备测试数据：将 python/input/test1~test3.jpg 放入 Data/mytest/jpg/（若尚未存在）
Fdir = fullfile(rootDir, 'Data', 'mytest');
jpgDir = fullfile(Fdir, 'jpg');
if ~isfolder(jpgDir)
    mkdir(jpgDir);
end
sampleSrcDir = fullfile(rootDir, '..', '..', '..', 'python', 'input');
sampleNames = {'test1.jpg', 'test2.jpg', 'test3.jpg'};
for k = 1:numel(sampleNames)
    dstFile = fullfile(jpgDir, sampleNames{k});
    srcFile = fullfile(sampleSrcDir, sampleNames{k});
    if ~isfile(dstFile) && isfile(srcFile)
        copyfile(srcFile, dstFile);
    end
end

FlagSetup;
Stiching3dParameterSetup;

% 运行两对连续视角拼接：test1 -> test2, test2 -> test3
main(Fdir, {'test1', 'test2'; 'test2', 'test3'}, 'Test', defaultPara);

fprintf('TRY DONE\n');
