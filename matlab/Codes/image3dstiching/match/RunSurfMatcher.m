function outFile = RunSurfMatcher(mode, Fdir, Img1, Img2, surfType, absThre, ratioThre)
% RUNSURFMATCHER Windows replacement for surfMatch*.sh scripts.
%   Calls compiled SURF-V1.0.8 Win64 executables and writes match files.

if strcmp(surfType, '_')
    surfType = '';
end

surfMatchesDir = fullfile(Fdir, 'surf_matches');
matchImgDir = fullfile(Fdir, 'match_images');
if ~isfolder(surfMatchesDir), mkdir(surfMatchesDir); end
if ~isfolder(matchImgDir), mkdir(matchImgDir); end

thisDir = fileparts(mfilename('fullpath'));
surfBinDir = fullfile(thisDir, '..', '..', 'third_party', 'SURF-V1.0.8');

surf1 = fullfile(Fdir, 'surf', [Img1 '.surf' surfType]);
surf2 = fullfile(Fdir, 'surf', [Img2 '.surf' surfType]);

switch lower(mode)
    case 'rcons'
        exePath = fullfile(surfBinDir, 'symmatchRConS_thre.exe');
        s1 = fullfile(Fdir, 'surf', ['RConS_' Img1 '.txt']);
        s2 = fullfile(Fdir, 'surf', ['RConS_' Img2 '.txt']);
        rs1 = fullfile(Fdir, 'surf', ['RConSRough_' Img1 '.txt']);
        rs2 = fullfile(Fdir, 'surf', ['RConSRough_' Img2 '.txt']);
        outFile = fullfile(surfMatchesDir, ...
            [Img1 '-' Img2 '.match_RConS' surfType '_' num2str(absThre) '_' num2str(ratioThre)]);
        cmd = sprintf('"%s" -abs %g -ratio %g -s -S1 "%s" -S2 "%s" -RS1 "%s" -RS2 "%s" -k1 "%s" -k2 "%s"', ...
            exePath, absThre, ratioThre, s1, s2, rs1, rs2, surf1, surf2);
    case 'occlu'
        exePath = fullfile(surfBinDir, 'OcluMatchRConS_thre.exe');
        s1 = fullfile(Fdir, 'surf', ['RConS_' Img1 '.txt']);
        s2 = fullfile(Fdir, 'surf', ['RConS_' Img2 '.txt']);
        rs1 = fullfile(Fdir, 'surf', ['RConSRough_' Img1 '.txt']);
        rs2 = fullfile(Fdir, 'surf', ['RConSRough_' Img2 '.txt']);
        surf1 = fullfile(Fdir, 'surf', [Img1 '.surfDense']);
        surf2 = fullfile(Fdir, 'surf', [Img2 '.surfDense']);
        outFile = fullfile(surfMatchesDir, [Img1 '-' Img2 '.match_RConS' surfType]);
        cmd = sprintf('"%s" -abs %g -ratio %g -s -S1 "%s" -S2 "%s" -RS1 "%s" -RS2 "%s" -k1 "%s" -k2 "%s"', ...
            exePath, absThre, ratioThre, s1, s2, rs1, rs2, surf1, surf2);
    otherwise
        exePath = fullfile(surfBinDir, 'symmatch_thre.exe');
        outFile = fullfile(surfMatchesDir, ...
            [Img1 '-' Img2 '.match' surfType '_' num2str(absThre) '_' num2str(ratioThre)]);
        cmd = sprintf('"%s" -abs %g -ratio %g -s -k1 "%s" -k2 "%s"', ...
            exePath, absThre, ratioThre, surf1, surf2);
end

[status, cmdOut] = system(cmd);
if status ~= 0
    warning('RunSurfMatcher:ExecError', 'SURF matcher exited with status %d: %s', status, cmdOut);
end

fid = fopen(outFile, 'w');
if fid == -1
    error('RunSurfMatcher:WriteError', 'Cannot open %s for writing.', outFile);
end

if strcmpi(mode, 'occlu')
    tok = regexp(cmdOut, 'Matched feature (\d+) in image 1 with feature (\d+) in image 2 ([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?) Ratio', 'tokens');
    for k = 1:numel(tok)
        fprintf(fid, '%s %s %s\n', tok{k}{1}, tok{k}{2}, tok{k}{3});
    end
else
    tok = regexp(cmdOut, 'Matched feature (\d+) in image 1 with feature (\d+) in image 2\.', 'tokens');
    for k = 1:numel(tok)
        fprintf(fid, '%s %s\n', tok{k}{1}, tok{k}{2});
    end
end
fclose(fid);
end
