function F = getFnpt(F0, x1_Nx2, x2_Nx2, weights)
% GETFNPT Nonlinear weighted Sampson-error refinement of fundamental matrix F.

n = size(x1_Nx2, 1);
if n < 8
    F = F0 / max(norm(F0, 'fro'), 1e-12);
    return;
end

x1h = [x1_Nx2'; ones(1, n)];
x2h = [x2_Nx2'; ones(1, n)];
[x1n, T1] = normalise2dpts(x1h);
[x2n, T2] = normalise2dpts(x2h);

if nargin < 4 || isempty(weights)
    sw = ones(n, 1);
else
    w = double(weights(:));
    w(~isfinite(w) | w <= 0) = 1.0;
    sw = sqrt(w);
end

Fn0 = inv(T2') * F0 * inv(T1);
[U, S, V] = svd(Fn0);
S(3, 3) = 0;
Fn0 = U * S * V';
fnorm = norm(Fn0, 'fro');
if fnorm > 0
    Fn0 = Fn0 / fnorm;
end

res0 = sampsonResiduals(Fn0(:), x1n, x2n, sw);
err0 = sum(res0 .^ 2);

opts = optimoptions('lsqnonlin', 'Algorithm', 'levenberg-marquardt', ...
    'Display', 'off', 'MaxIterations', 40, 'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10);
try
    fopt = lsqnonlin(@(f) sampsonResiduals(f, x1n, x2n, sw), Fn0(:), [], [], opts);
    Fn = reshape(fopt, 3, 3);
    [U, S, V] = svd(Fn);
    S(3, 3) = 0;
    Fn = U * S * V';
    Fn = Fn / max(norm(Fn, 'fro'), 1e-12);
    res1 = sampsonResiduals(Fn(:), x1n, x2n, sw);
    if sum(res1 .^ 2) <= err0 * 1.05 && all(isfinite(Fn(:)))
        F = T2' * Fn * T1;
    else
        F = F0;
    end
catch
    F = F0;
end

[U, S, V] = svd(F);
S(3, 3) = 0;
F = U * S * V';
F = F / max(norm(F, 'fro'), 1e-12);
end

function r = sampsonResiduals(f, x1, x2, sw)
Fn = reshape(f, 3, 3);
Fx1 = Fn * x1;
Ftx2 = Fn' * x2;
num = sum(x2 .* Fx1, 1)';
den = sqrt(max(Fx1(1, :).^2 + Fx1(2, :).^2 + Ftx2(1, :).^2 + Ftx2(2, :).^2, 1e-12))';
r = sw .* (num ./ den);
end
