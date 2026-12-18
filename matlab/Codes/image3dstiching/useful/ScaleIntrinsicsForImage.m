function outPara = ScaleIntrinsicsForImage(defaultPara, I1, I2)
% SCALEINTRINSICSFORIMAGE Scale default 2272x1704 Make3D intrinsics to actual image size.
%   Preserves exact default intrinsics when images are 2272x1704 (4:3), and scales
%   fx, fy, Ox, Oy proportionally for arbitrary resolutions and portrait orientation.

outPara = defaultPara;
[h1, w1, ~] = size(I1);
outPara.InrinsicK1 = buildScaledK(defaultPara, w1, h1);
if nargin >= 3 && ~isempty(I2)
    [h2, w2, ~] = size(I2);
    outPara.InrinsicK2 = buildScaledK(defaultPara, w2, h2);
else
    outPara.InrinsicK2 = outPara.InrinsicK1;
end
end

function K = buildScaledK(p, w, h)
if w >= h
    sx = w / 2272;
    sy = h / 1704;
    fx = p.fx * sx;
    fy = p.fy * sy;
    ox = p.Ox * sx;
    oy = p.Oy * sy;
else
    % Portrait orientation swaps sensor axes
    sx = w / 1704;
    sy = h / 2272;
    fx = p.fy * sx;
    fy = p.fx * sy;
    ox = p.Oy * sx;
    oy = p.Ox * sy;
end
K = [fx, 0, ox; 0, -fy, oy; 0, 0, 1];
end
