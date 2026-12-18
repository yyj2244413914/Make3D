function h = plotmatches(I1, I2, f1, f2, matches, varargin)
% PLOTMATCHES Visualize feature matches between two images I1 and I2.

stacking = 'v';
for k = 1:2:(numel(varargin) - 1)
    if strcmpi(varargin{k}, 'Stacking')
        stacking = varargin{k + 1};
    end
end

[h1, w1, c1] = size(I1);
[h2, w2, c2] = size(I2);
if c1 == 1 && c2 == 3, I1 = repmat(I1, [1 1 3]); end
if c2 == 1 && c1 == 3, I2 = repmat(I2, [1 1 3]); end
c = size(I1, 3);

if strcmpi(stacking, 'h')
    H = max(h1, h2);
    canvas = zeros(H, w1 + w2, c, class(I1));
    canvas(1:h1, 1:w1, :) = I1;
    canvas(1:h2, (w1+1):(w1+w2), :) = I2;
    ox = w1;
    oy = 0;
else
    W = max(w1, w2);
    canvas = zeros(h1 + h2, W, c, class(I1));
    canvas(1:h1, 1:w1, :) = I1;
    canvas((h1+1):(h1+h2), 1:w2, :) = I2;
    ox = 0;
    oy = h1;
end

h = imshow(canvas);
hold on;
if ~isempty(matches)
    x1 = f1(1, matches(1, :));
    y1 = f1(2, matches(1, :));
    x2 = f2(1, matches(2, :)) + ox;
    y2 = f2(2, matches(2, :)) + oy;
    plot([x1; x2], [y1; y2], 'y-', 'LineWidth', 0.8);
    plot(x1, y1, 'g.');
    plot(x2, y2, 'r.');
end
hold off;
drawnow;
end
