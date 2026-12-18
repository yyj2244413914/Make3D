function [lamda1, lamda2, Error] = TriangulateDepth(defaultPara, R, T, x_calib)
% TRIANGULATEDEPTH Estimate depths along two camera rays by linear least squares.
%   Renamed from triangulation.m to avoid shadowing MATLAB built-in triangulation.

Q1 = R * x_calib(1:3, :);
Q2 = x_calib(4:6, :);
NumRay = size(x_calib, 2);
T = T(:);

if NumRay == 0
    lamda1 = zeros(1, 0);
    lamda2 = zeros(1, 0);
    Error = zeros(1, 0);
    return;
end

% Vectorized 2x2 least squares solve: min || l1 * q1 - l2 * q2 + T ||^2
a11 = sum(Q1 .* Q1, 1);
a12 = -sum(Q1 .* Q2, 1);
a22 = sum(Q2 .* Q2, 1);
b1 = -(Q1' * T)';
b2 = (Q2' * T)';

detA = a11 .* a22 - a12 .* a12;
bad = abs(detA) < 1e-12;
detSafe = detA;
detSafe(bad) = 1.0;

lamda1 = (a22 .* b1 - a12 .* b2) ./ detSafe;
lamda2 = (a11 .* b2 - a12 .* b1) ./ detSafe;
lamda1(bad) = 0;
lamda2(bad) = 0;
lamda1(lamda1 < 0) = 0;
lamda2(lamda2 < 0) = 0;

res = (R * (x_calib(1:3, :) .* repmat(lamda1, 3, 1)) + repmat(T, 1, NumRay)) - ...
      (x_calib(4:6, :) .* repmat(lamda2, 3, 1));
Error = sqrt(sum(res .^ 2, 1));
end
