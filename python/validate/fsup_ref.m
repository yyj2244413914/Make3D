% 直接检验 f_sup_old 的中间量
S = load('E:\Make3D\python\validate\matlab_pred.mat', 'MedSup', 'FeatureSup', 'Sup');
MedSup = S.MedSup;
sup1 = S.Sup{1};
[yn, xn] = size(MedSup);
fprintf('size(MedSup): %d x %d\n', yn, xn);
mask = (MedSup == 13);
[y, x] = find(mask);
fprintf('label13 pixels: %d\n', numel(y));
fprintf('prctile(y,50) = %.6f  /yn = %.6f\n', prctile(y,50), prctile(y,50)/yn);
fprintf('prctile(x,50) = %.6f  /xn = %.6f\n', prctile(x,50), prctile(x,50)/xn);
fprintf('FeatureSup(:,13) = '); fprintf('%.6f ', full(S.FeatureSup(:,13))); fprintf('\n');
% SFeaMax
P = load('E:\Make3D\matlab\Parameters\SFeaMax.mat');
fprintf('SFeaMax = '); fprintf('%.4f ', P.SFeaMax); fprintf('\n');
