% 保存 FeaVectorPics（genFeaVectorNew 的输出）供逐元素对比
cd('E:\Make3D\matlab\Codes\LearningCode');
addpath(genpath('E:\Make3D\matlab\Codes\LearningCode'));
S = load('E:\Make3D\python\validate\matlab_pred.mat', 'TextureFeature', 'FeatureSup');
f = S.TextureFeature.Abs;
fsup = S.FeatureSup;
Default = SetupDefault_New('pic1', 'E:/Make3D/matlab/Parameters/', './', './scratch', []);
FeaVectorPics = genFeaVectorNew(Default, f, fsup, [1:Default.VertYNuDepth], [1:Default.HoriXNuDepth], 1, 0);
save('E:\Make3D\python\validate\feavec_ref.mat', 'FeaVectorPics', 'Default');
fprintf('FEAVEC REF DONE %d x %d\n', size(FeaVectorPics,1), size(FeaVectorPics,2));
