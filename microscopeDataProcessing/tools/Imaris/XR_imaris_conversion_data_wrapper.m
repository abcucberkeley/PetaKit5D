function XR_imaris_conversion_data_wrapper(dataPaths, varargin)
% Dataset level wrapper to convert dataset to Imaris file.
%
%
% Required inputs:
%           dataPaths : char or cell array. Directory paths for the datasets. Either a string for a single dataset or a cell array of paths for several datasets with same experimental settings.
%
% Parameters (as 'specifier'-value pairs):
%       resultDirName : char (default: 'imaris'). Result directory under data paths.
%           overwrite : true|false (default: false). Overwrite existing results
%     channelPatterns : a cell array (default: {'CamA_ch0', 'CamA_ch1', 'CamB_ch0'}).  Channel identifiers for included channels. 
%          pixelSizes : 1x3 vector (default: [0.108, 0.108, 0.108]). Pixel sizes in um, in yxz order.
%            zarrFile : true|false (default: false). Use Zarr file as input.
%           blockSize : 1x3 vector (default: [64, 64, 64]). Block/chunk size for Imaris output.
%           inputBbox : empty or 1x6 vector (default: []). Input bounding box for crop. Definiation: [ymin, xmin, zmin, ymax, xmax, zmax].
%       converterPath : empty or char (default: ''). Converter binary path. If empty, use the default one within the software.
%        parseCluster : true|false (default: true). Use slurm cluster for the processing.
%       masterCompute : true|false (default: true). Master job node is involved in the processing.
%           jobLogDir : char (default: '../job_logs'). Path for the slurm job logs.
%         cpusPerTask : a number (default: 24). The number of cpu cores per task for slurm job submission.
%                uuid : empty or a uuid string (default: ''). uuid string as part of the temporate result paths.
%             mccMode : true|false (default: false). Use mcc mode.
%          configFile : empty or char (default: ''). Path for the config file for job submission.
%
% The converter (Parallel_Imaris_Writer) converts uint8, uint16, uint32 and
% single data of one class: files of other classes, or of several classes,
% are refused before anything is written (convert them to uint16 or single
% first), as are files of different sizes and an inputBbox outside a file:
% all datasets are checked before any result folder is made or cleared. The
% channels are named after the channel patterns. A conversion that fails is
% an error.
%
%
% Author: Xiongtao Ruan (06/23/2022)


ip = inputParser;
ip.CaseSensitive = false;
ip.KeepUnmatched = true;
ip.addRequired('dataPaths', @(x) ischar(x) || iscell(x));
ip.addParameter('resultDirName', 'imaris',  @(x) ischar(x));
ip.addParameter('overwrite', false,  @(x) islogical(x));
ip.addParameter('channelPatterns', {'CamA_ch0', 'CamA_ch1', 'CamB_ch0'}, @iscell);
ip.addParameter('pixelSizes', [0.108, 0.108, 0.108], @isnumeric);
ip.addParameter('zarrFile', false, @islogical);
ip.addParameter('blockSize', [64, 64, 64], @isnumeric);
ip.addParameter('inputBbox', [], @isnumeric);
ip.addParameter('converterPath', '', @ischar);
ip.addParameter('parseCluster', true, @islogical);
ip.addParameter('masterCompute', true, @islogical);
ip.addParameter('jobLogDir', '../job_logs', @ischar);
ip.addParameter('cpusPerTask', 24, @isnumeric);
ip.addParameter('uuid', '', @ischar);
ip.addParameter('mccMode', false, @islogical);
ip.addParameter('configFile', '', @ischar);

ip.parse(dataPaths, varargin{:});

% parameters
pr = ip.Results;
resultDirName = pr.resultDirName;
overwrite = pr.overwrite;
channelPatterns = pr.channelPatterns;
pixelSizes = pr.pixelSizes;
zarrFile = pr.zarrFile;
blockSize = pr.blockSize;
inputBbox = pr.inputBbox;
converterPath = pr.converterPath;
parseCluster = pr.parseCluster;
masterCompute = pr.masterCompute;
jobLogDir = pr.jobLogDir;
cpusPerTask = pr.cpusPerTask;
uuid = pr.uuid;
mccMode = pr.mccMode;
configFile = pr.configFile;

if isempty(uuid)
    if ispc
        uuid = num2str(randi(1024));
    else
        uuid = get_uuid();
    end
end

% if converter path is not provided, use the default one in the repo
if isempty(converterPath)
    mfilePath = fileparts(which(mfilename));
    if ispc
        mfilePath = strrep(mfilePath, '\', '/');
        converterPath = sprintf('%s/Parallel_Imaris_Writer/windows/parallelimariswriter', mfilePath);        
    elseif ismac
        converterPath = sprintf('%s/Parallel_Imaris_Writer/macArm/parallelimariswriter', mfilePath);
    else
        converterPath = sprintf('%s/Parallel_Imaris_Writer/linux/parallelimariswriter', mfilePath);
    end
end

% suppress directory exists warning (restored on return)
warnState = warning('off', 'MATLAB:MKDIR:DirectoryExists');
restoreWarnings = onCleanup(@() warning(warnState));

if ischar(dataPaths)
    dataPaths = {dataPaths};
end

nd = numel(dataPaths);
for d = 1 : nd
    dataPath = dataPaths{d};
    if ispc
        dataPath = strrep(dataPath, '\', '/');
    end
    if ~strcmp(dataPath(end), '/')
        dataPaths{d} = [dataPath, '/'];
    else
        dataPaths{d} = dataPath;
    end
end

if numel(overwrite) == 1
    overwrite = repmat(overwrite, 1, 2);
end

% inputBbox: [ymin, xmin, zmin, ymax, xmax, zmax], 1-based and inclusive
if ~isempty(inputBbox) && (numel(inputBbox) ~= 6 || any(inputBbox ~= round(inputBbox)) || ...
        any(inputBbox(1 : 3) < 1) || any(inputBbox(1 : 3) > inputBbox(4 : 6)))
    error('XR_imaris_conversion_data_wrapper:badBbox', ['inputBbox %s is not a box [ymin, xmin, zmin, ' ...
        'ymax, xmax, zmax] of whole numbers with 1 <= min <= max.'], mat2str(inputBbox));
end

% check if a slurm-based computing cluster exists
if parseCluster
    [parseCluster, job_log_fname, job_log_error_fname, slurm_constraint_str] = checkSlurmCluster(dataPath, jobLogDir);
end

% handle output directories.
imsName = 'imaris';
if ~isempty(resultDirName)
    imsName = resultDirName;
end
    
imsPaths = cell(nd, 1);
inputFullpaths = cell(nd, 1);
tmpFsns = cell(nd, 1);
tmpFullpaths = cell(nd, 1);
outputFullpaths = cell(nd, 1);
ffsns = cell(nd, 1);
% check every dataset before any result folder is made or cleared
for d = 1 : nd
    dataPath = dataPaths{d};
    dataPath_fst = dataPath;        
    if iscell(dataPath)
        dataPath_fst = dataPath{1};
    end
    
    [~, fsn] = dataset_files(dataPath_fst, zarrFile, channelPatterns);

    if ~isempty(fsn)
        inputFullpaths{d} = sprintf('%s/%s', dataPath_fst, fsn{1});
    else
        warning('Folder %s does not contain any file that contains the given channel patterns!', dataPath);
        continue;
    end
    % the converter takes the size of the first file for every time point
    % and channel, so files of other sizes would be written wrong
    fns = dataset_files(dataPath, zarrFile, channelPatterns);
    check_image_sizes(fns, inputBbox);
    % the converter converts uint8, uint16, uint32 and single data of one
    % class, and would fail on others only in its task
    check_image_classes(fns, zarrFile);
    [~, ffsns{d}] = fileparts(fsn{1});
end

for d = 1 : nd
    if isempty(inputFullpaths{d})
        continue;
    end
    dataPath_fst = dataPaths{d};
    if iscell(dataPath_fst)
        dataPath_fst = dataPath_fst{1};
    end
    ffsn = ffsns{d};

    imsPath = [dataPath_fst, imsName, '/'];
    if overwrite(1) && exist(imsPath, 'dir')
        rmdir(imsPath, 's');
    end
    if ~exist(imsPath, 'dir')
        mkdir(imsPath);
        fileattrib(imsPath, '+w', 'g');
    end
    imsPaths{d} = imsPath;
    if ~ispc
        if strcmp(imsPath(1 : 2), '~/')
            homedir = getenv('HOME');
            imsPath = sprintf('%s%s', homedir, imsPath(2 : end));
        end
    end
    tmpFsns{d} = sprintf('%s_%s', ffsn, uuid);
    tmpFullpaths{d} = sprintf('%s%s_%s.ims', imsPath, ffsn, uuid);
    outputFullpaths{d} = sprintf('%s%s.ims', imsPath, ffsn);
    
    % save parameters
    save('-v7.3', [imsPath, 'parameters.mat'], 'pr');
    writeJsonFile(pr, [imsPath, 'parameters.json']);
end

%% setup jobs and computing

channelPatterns_str = strjoin(channelPatterns, ',');
voxelsize_str = strrep(num2str(pixelSizes, '%.20f,'), ' ', '');
type_str = 'tiff';
if zarrFile
    type_str = 'zarr';
end
% optional flags, also include flag str
blockSize_str = strrep(num2str(blockSize, '%d,'), ' ', '');

bbox_str = '';
if ~isempty(inputBbox)
    % the converter's -B is 0-based and end-exclusive along the input's axes
    % (y, x, z); inputBbox is 1-based and inclusive, so the crop started one
    % row, column and slice late
    bbox_str = sprintf('-B %s', strrep(num2str([inputBbox(1 : 3) - 1, inputBbox(4 : 6)], '%d,'), ' ', ''));
end

func_strs = cell(nd, 1);
for d = 1 : nd
    dataPath_str = dataPaths{d};
    if isempty(outputFullpaths{d})
        continue;
    end
    if iscell(dataPaths{d})
        dataPath_str = strjoin(dataPaths{d}, ',');
    end 
    if ispc
        rename_str = sprintf('powershell -command "mv "%s" "%s""', tmpFullpaths{d}, outputFullpaths{d});
    else
        rename_str = sprintf('mv "%s" "%s"', tmpFullpaths{d}, outputFullpaths{d});
    end

    % the converter exits with an error (after an "ERROR:" line) when the
    % conversion fails, and the output is then not renamed
    func_strs{d} = sprintf('"%s" -P "%s" -F "%s" -n "%s" -r %s -v %s -o "%s" -b %s %s && %s', converterPath, ...
        channelPatterns_str, dataPath_str, tmpFsns{d}, type_str, voxelsize_str, imsPaths{d}, ...
        blockSize_str, bbox_str, rename_str);
end

% use slurm job wrapper for computing (the datasets with files: an empty
% path of a skipped one made the framework fail)
is_task = ~cellfun(@isempty, outputFullpaths(:));
is_failed = false(nd, 1);
if any(is_task)
    is_done_flag = generic_computing_frameworks_wrapper(inputFullpaths(is_task), outputFullpaths(is_task), ...
        func_strs(is_task), 'cpusPerTask', cpusPerTask, 'parseCluster', parseCluster, 'masterCompute', masterCompute, ...
        'language', 'bash', jobLogDir=jobLogDir, mccMode=mccMode, configFile=configFile);
    is_failed(is_task) = ~is_done_flag(:);
end

% a failed conversion: the converter's error is in the output of the task
% (or its job log)
if any(is_failed)
    % the framework's lock of a local task (<output name>.tmp) would hold a
    % rerun for 3 minutes
    for d = find(is_failed(:)')
        [outPath, outName] = fileparts(outputFullpaths{d});
        lockFn = sprintf('%s/%s.tmp', outPath, outName);
        if exist(lockFn, 'file')
            delete(lockFn);
        end
    end
    error('XR_imaris_conversion_data_wrapper:conversionFailed', ['The conversion to %s failed; the ' ...
        'converter''s ERROR line is in the output of its task (or its job log).'], ...
        strjoin(outputFullpaths(is_failed), ', '));
end

end


function [fns, fsns] = dataset_files(folders, zarrFile, channelPatterns)
% the files of a dataset that the converter takes: the files of its folders
% whose names contain a channel pattern, .tif and .tiff (in any case) for
% tiff input, .zarr for zarr input, as the converter finds them. fns are the
% full paths, fsns the names, in the listing's order

if ischar(folders)
    folders = {folders};
end
fns = {};
fsns = {};
for i = 1 : numel(folders)
    folder = folders{i};
    if isempty(folder)
        continue;
    end
    if ~endsWith(folder, '/')
        folder = [folder, '/'];
    end
    dir_info = dir(folder);
    names = {dir_info.name}';
    if zarrFile
        is_input = endsWith(names, '.zarr');
    else
        is_input = endsWith(names, {'.tif', '.tiff'}, 'IgnoreCase', true);
    end
    is_input = is_input & contains(names, channelPatterns);
    fns = [fns; strcat(folder, names(is_input))]; %#ok<AGROW>
    fsns = [fsns; names(is_input)]; %#ok<AGROW>
end

end


function [] = check_image_classes(fns, zarrFile)
% the files are of one class the converter converts (uint8, uint16, uint32
% or single): it refuses other classes (double, signed integers, ...) and
% files of different classes. A class that can't be read here (e.g., a zarr
% v3 array) is left to the converter

supported = {'uint8', 'uint16', 'uint32', 'single'};
classes = cell(numel(fns), 1);
for i = 1 : numel(fns)
    classes{i} = file_class(fns{i}, zarrFile);
end
known = find(~cellfun(@isempty, classes));
if isempty(known)
    return;
end
k = known(find(~ismember(classes(known), supported), 1));
if ~isempty(k)
    error('XR_imaris_conversion_data_wrapper:unsupportedClass', ['%s is of class %s; the converter ' ...
        '(Parallel_Imaris_Writer) converts uint8, uint16, uint32 and single data: convert it to uint16 ' ...
        'or single first.'], fns{k}, classes{k});
end
k = known(find(~strcmp(classes(known), classes{known(1)}), 1));
if ~isempty(k)
    error('XR_imaris_conversion_data_wrapper:classMismatch', ['The files to convert differ in class ' ...
        '(%s: %s, %s: %s); every time point and channel must have one class.'], fns{known(1)}, ...
        classes{known(1)}, fns{k}, classes{k});
end

end


function [cls] = file_class(fn, zarrFile)
% a file's class without reading its data ('' if unknown)

cls = '';
try
    if zarrFile
        zInfo = getZarrInfo(fn);
        dtypes = {'b1', 'logical'; 'i1', 'int8'; 'u1', 'uint8'; 'i2', 'int16'; 'u2', 'uint16'; ...
            'i4', 'int32'; 'u4', 'uint32'; 'i8', 'int64'; 'u8', 'uint64'; 'f2', 'half'; 'f4', 'single'; ...
            'f8', 'double'};
        k = find(strcmp(dtypes(:, 1), zInfo.ddtype(end - 1 : end)), 1);
        if ~isempty(k)
            cls = dtypes{k, 2};
        end
    else
        cls = char(getImageDataType(fn));
    end
catch
end

end


function [] = check_image_sizes(fns, inputBbox)
% the files of a dataset (those of its folders with the channel patterns)
% have one size, or all contain inputBbox (the converter crops each to it):
% the converter takes the size of the first file for every time point and
% channel, and would write the others wrong

if isempty(inputBbox) && numel(fns) < 2
    return;
end
sz = ones(numel(fns), 3);
for i = 1 : numel(fns)
    s = getImageSize(fns{i});
    sz(i, 1 : numel(s)) = s;
end
if isempty(inputBbox)
    k = find(any(sz ~= sz(1, :), 2), 1);
    if ~isempty(k)
        error('XR_imaris_conversion_data_wrapper:sizeMismatch', ['The files to convert differ in size ' ...
            '(%s: %s, %s: %s); the converter takes the size of the first file for every time point and ' ...
            'channel. Crop them to one size with inputBbox, or convert them apart.'], fns{1}, ...
            mat2str(sz(1, :)), fns{k}, mat2str(sz(k, :)));
    end
else
    k = find(any(sz < inputBbox(4 : 6), 2), 1);
    if ~isempty(k)
        error('XR_imaris_conversion_data_wrapper:sizeMismatch', ['%s (%s) does not contain inputBbox %s, ' ...
            'to which the converter crops every time point and channel.'], fns{k}, mat2str(sz(k, :)), ...
            mat2str(inputBbox));
    end
end

end
