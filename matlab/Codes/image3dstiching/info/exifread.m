function info = exifread(imgPath)
% EXIFREAD Windows-compatible EXIF reader using MATLAB imfinfo.
%   Returns a struct with Width, Height, DigitalCamera (when present),
%   and standard imfinfo fields without requiring Linux external tools.

raw = imfinfo(imgPath);
if numel(raw) > 1
    raw = raw(1);
end
info = raw;
if ~isfield(info, 'DigitalCamera') || isempty(info.DigitalCamera)
    info.DigitalCamera = struct();
end
end
