% 保存 genFeaVectorNew 内部 maskNeibor（各 shift 的中心采样索引）供对比
cd('E:\Make3D\matlab\Codes\LearningCode');
addpath(genpath('E:\Make3D\matlab\Codes\LearningCode'));
Default = SetupDefault_New('pic1', 'E:/Make3D/matlab/Parameters/', './', './scratch', []);
VList = [1:Default.VertYNuDepth];   % 55
HList = [1:Default.HoriXNuDepth];   % 305
shift = [0 0; -1 0; 1 0; 0 -1; 0 1];
Masks = zeros(numel(VList)*numel(HList), 5);
for l = 1:5
    [Ix Iy] = meshgrid(max(min(HList+shift(l,1),Default.HoriXNuDepth),1), ...
                       max(min(VList+shift(l,2),Default.VertYNuDepth),1));
    maskNeibor = sub2ind([Default.VertYNuDepth, Default.HoriXNuDepth], Iy(:), Ix(:));
    Masks(:, l) = maskNeibor;
end
save('E:\Make3D\python\validate\maskneibor_ref.mat', 'Masks');
fprintf('MASKNIB REF DONE\n');
