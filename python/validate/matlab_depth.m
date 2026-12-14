% 验证脚本：在 MATLAB 里跑 Make3D 预测管线（不含 MRF），保存 Predicted.depthMap
% 供与 Python 版对比。用 matlab -batch 运行。
cd('E:\Make3D\matlab\Codes\LearningCode');
InitialPath(false);

img = imread('E:\Make3D\Assets\pic1.png');
if size(img,3) > 3
    img = img(:,:,1:3);
end

Default = SetupDefault_New('pic1', 'E:/Make3D/matlab/Parameters/', './', './scratch', []);

[MedSup, Sup, Default, SupNeighborTable] = gen_Sup_efficient(Default, img);

[TextureFeature, TextSup] = GenTextureFeature_InnerMulSup(Default, img, Sup{2}, Sup{1}, ...
    imresize(MedSup, [Default.TrainVerYSize Default.TrainHoriXSize], 'nearest'), 1);

[FeatureSup] = f_sup_old(Default, Sup{1}, MedSup, SupNeighborTable);

[Predicted] = gen_predicted(Default, TextureFeature.Abs, FeatureSup, [1 2]);

outdir = 'E:\Make3D\python\validate';
if ~exist(outdir, 'dir'), mkdir(outdir); end
save(fullfile(outdir, 'matlab_pred.mat'), 'Predicted', 'MedSup', 'Sup', 'TextureFeature', 'FeatureSup');
fprintf('VALIDATION DONE. depth range [%.3f %.3f]\n', min(Predicted.depthMap(:)), max(Predicted.depthMap(:)));
