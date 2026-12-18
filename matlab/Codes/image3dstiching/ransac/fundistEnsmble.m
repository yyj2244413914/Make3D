function d = fundistEnsmble(F, x)
% FUNDISTENSMBLE Compute per-match Sampson squared geometric error for F.

x1 = x(1:3, :);
x2 = x(4:6, :);
Fx1 = F * x1;
Ftx2 = F' * x2;
x2tFx1 = sum(x2 .* Fx1, 1);
denom = Fx1(1, :).^2 + Fx1(2, :).^2 + Ftx2(1, :).^2 + Ftx2(2, :).^2;
denom = max(denom, 1e-12);
d = (x2tFx1 .^ 2) ./ denom;
end
