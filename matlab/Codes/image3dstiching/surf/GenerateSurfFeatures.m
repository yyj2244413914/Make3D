function GenerateSurfFeatures(Fdir, imgName, thres, surfType)
% GENERATESURFFEATURES Generate PGM grayscale image and Mikolajczyk SURF-128 file.
%   Replaces surfFeature_thre.sh (ImageMagick convert + Linux surf.ln) using
%   MATLAB Image Processing and Computer Vision Toolbox.

if nargin < 4 || strcmp(surfType, '_')
    surfType = '';
end

pgmDir = fullfile(Fdir, 'pgm');
surfDir = fullfile(Fdir, 'surf');
if ~isfolder(pgmDir), mkdir(pgmDir); end
if ~isfolder(surfDir), mkdir(surfDir); end

jpgPath = fullfile(Fdir, 'jpg', [imgName '.jpg']);
if ~isfile(jpgPath)
    jpgPath = fullfile(Fdir, 'jpg', [imgName '.JPG']);
end
pgmPath = fullfile(Fdir, 'pgm', [imgName '.pgm']);
surfPath = fullfile(Fdir, 'surf', [imgName '.surf' surfType]);

I = imread(jpgPath);
if size(I, 3) > 1
    Igray = rgb2gray(I);
else
    Igray = I;
end
if ~isfile(pgmPath)
    imwrite(Igray, pgmPath);
end

% Map legacy OpenSURF Hessian threshold (~15000..30000) to MATLAB MetricThreshold
if thres >= 5000
    metricThresh = max(100, thres / 50);
else
    metricThresh = max(100, thres);
end

pts = detectSURFFeatures(Igray, 'MetricThreshold', metricThresh, ...
    'NumOctaves', 4, 'NumScaleLevels', 4);
if pts.Count < 300 && metricThresh > 150
    pts = detectSURFFeatures(Igray, 'MetricThreshold', 150, ...
        'NumOctaves', 4, 'NumScaleLevels', 4);
end

[features, validPts] = extractFeatures(Igray, pts, ...
    'Method', 'SURF', 'SURFSize', 128, 'Upright', true);

nPts = validPts.Count;
fid = fopen(surfPath, 'w');
if fid == -1
    error('GenerateSurfFeatures:FileOpenFailed', 'Cannot open %s for writing.', surfPath);
end
fprintf(fid, '129\n%d\n', nPts);

if nPts > 0
    loc = double(validPts.Location);
    scales = double(validPts.Scale);
    lap = double(validPts.SignOfLaplacian);
    lap(lap == 0) = 1;
    a_val = 1.0 ./ ((2.5 * scales) .^ 2);
    data = [loc(:, 1), loc(:, 2), a_val, zeros(nPts, 1), a_val, lap, double(features)];
    fmt = [repmat('%.6f ', 1, 5), '%d', repmat(' %.6g', 1, 128), '\n'];
    fprintf(fid, fmt, data');
end

fclose(fid);
end
