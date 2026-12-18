function [DepthScale] = UniformDepthScale(defaultPara, D, lamda, wei)
% UNIFORMDEPTHSCALE Exact weighted L1 1D depth scale estimator (s >= 0).
%   Minimizes sum(abs((D * s - lamda) .* wei)) over s >= 0 via weighted median,
%   avoiding external YALMIP/SeDuMi dependencies.

D = D(:);
lamda = lamda(:);
if nargin < 4 || isempty(wei)
    wei = ones(size(D));
else
    wei = wei(:);
end

valid = isfinite(D) & isfinite(lamda) & isfinite(wei) & (abs(D) > 1e-12) & (abs(wei) > 0);
D = D(valid);
lamda = lamda(valid);
wei = abs(wei(valid));

if isempty(D)
    DepthScale = 1;
    return;
end

% Rewrite |(D_i * s - lamda_i) * w_i| = (|D_i| * w_i) * |s - lamda_i / D_i|
ratios = lamda ./ D;
weights = abs(D) .* wei;

[ratios_sorted, order] = sort(ratios);
w_sorted = weights(order);
halfW = 0.5 * sum(w_sorted);
cumW = cumsum(w_sorted);
idx = find(cumW >= halfW, 1, 'first');
DepthScale = max(0, ratios_sorted(idx));
if ~isfinite(DepthScale) || DepthScale <= 0
    DepthScale = 1;
end
end
