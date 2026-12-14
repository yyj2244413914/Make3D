% 官方多图重建入口试跑脚本（Windows/PowerShell）
% 用法: matlab -batch "run('E:\Make3D\matlab\Codes\image3dstiching\try_multi.m')"
%
% 注意：这是官方 2007 年的原始入口，未做任何修补 —— 预期会报错
%（详见 docs/image3dstiching_analysis.md 的 bug 清单）。本脚本只用于观察原始行为。

cd(fileparts(mfilename('fullpath')));

image3dstichingSetPath      % 加路径（部分目录不存在会出无害警告）

FlagSetupTestPairNew;       % 生成 Flag 结构（脚本，写入当前工作区）

Fdir = 'E:\Make3D\matlab\Codes\image3dstiching\Data\mytest';   % 数据集目录
Stiching3dParameterSetup;   % 生成 defaultPara（脚本，依赖上面两个变量）

main(Fdir, {'img1', 'img2'}, 'Test', defaultPara);   % 官方主入口

fprintf('TRY DONE\n');
