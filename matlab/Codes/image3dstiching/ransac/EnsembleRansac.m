function SampsonDist = EnsembleRansac(defaultPara, x, fittingfn, distfn, degenfn, s, distrib, maxSamples, feedback)
% ENSEMBLERANSAC Residual-distribution sampler for kurtosis-weighted RANSAC.
%   Generates up to maxSamples 8-point fundamental matrix hypotheses weighted by
%   distrib and returns [nValidSamples x nMatches] Sampson distances.

nPts = size(x, 2);
if nPts < s || maxSamples <= 0
    SampsonDist = ones(4, max(nPts, 1));
    return;
end

[x1n, T1] = normalise2dpts(x(1:3, :));
[x2n, T2] = normalise2dpts(x(4:6, :));
xn = [x1n; x2n];

w = double(distrib(:));
w(~isfinite(w) | w < 0) = 0;
if sum(w) <= 0
    w = ones(nPts, 1);
end
w = w / sum(w);

nTrials = min(maxSamples, 2000);
SampsonDist = zeros(nTrials, nPts);
validCount = 0;

for k = 1:nTrials
    ind = weightedSampleNoReplace(w, s);
    xk = xn(:, ind);
    if ~isempty(degenfn) && feval(degenfn, xk)
        continue;
    end
    Fn = feval(fittingfn, xk);
    if isempty(Fn)
        continue;
    end
    if iscell(Fn)
        Fn = Fn{1};
    end
    if any(~isfinite(Fn(:)))
        continue;
    end
    F = T2' * Fn * T1;
    validCount = validCount + 1;
    SampsonDist(validCount, :) = feval(distfn, F, x);
end

if validCount < 4
    SampsonDist = ones(nPts, 4);
else
    SampsonDist = SampsonDist(1:validCount, :)';
end
end

function ind = weightedSampleNoReplace(w, s)
n = numel(w);
ind = zeros(1, s);
wt = w(:);
for j = 1:s
    tot = sum(wt);
    if tot <= 0
        remIdx = find(wt >= 0);
        pick = remIdx(randi(numel(remIdx)));
    else
        cdf = cumsum(wt / tot);
        pick = find(cdf >= rand(), 1, 'first');
        if isempty(pick), pick = n; end
    end
    ind(j) = pick;
    wt(pick) = -1;
end
end
