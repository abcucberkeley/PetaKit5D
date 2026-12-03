function [dtype] = getImageDataType(filePath, zarrFile)
% Get image data type without loading the image
% 
% 
% Author: Xiongtao Ruan (04/2023)


% warning ('off','all');

if nargin < 2
    zarrFile = false;
end

% (.TIF and .TIFF too, as the Imaris converter and tifffile take them)
if endsWith(filePath, {'tif', 'tiff'}, 'IgnoreCase', true)
    % directly call Big Image Tiff Reader using in MPageTiffAdapter.m
    tobj = matlab.io.internal.BigImageTiffReader(filePath);
    dtype = tobj.MLType;
elseif strcmp(filePath(end - 3 : end), 'zarr') || zarrFile
    zInfo = getZarrInfo(filePath);
    dtype = zInfo.dtype;
else
    error('Unknown data type, currently only tiff and zarr files are supported!')
end


end

