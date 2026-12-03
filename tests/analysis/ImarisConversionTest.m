classdef ImarisConversionTest < pktest.TestCase
    % XR_imaris_conversion_data_wrapper ("Imaris converter" in
    % demo_useful_tools.m). It shells out to the bundled
    % Parallel_Imaris_Writer executable for this platform (via system()),
    % so this also checks that the executable and its libraries run.
    %
    % The image data in the .ims file is LZ4-compressed, which MATLAB's
    % HDF5 library can't decode without the filter plugin, so the tests
    % check structure, attributes and histograms instead of voxels.

    properties (Constant)
        ImSize = [40, 32, 20]
        PixelSizes = [0.108, 0.108, 0.2]
        Cams = {'CamA', 'CamB'}
        Fsn = 'Scan_Iter_%04d_0000_%s_ch0_CAM1_stack0000_488nm_0000000msec_0106060251msecAbs_000x_000y_000z_0000t'
    end

    properties (TestParameter)
        inputType = {'tiff', 'zarr'}
    end

    methods (Test, TestTags = {'Integration'})
        function convertsChannelsAndTimePoints(testCase)
            % two channels (8c93f1b regression: with several channel
            % patterns no file was selected) and two time points
            [dataPath, maxVals] = testCase.writeTimeSeries();
            imsFn = testCase.convert(dataPath, 'tiff');

            for t = 0 : 1
                for c = 0 : 1
                    g = sprintf('/DataSet/ResolutionLevel 0/TimePoint %d/Channel %d', t, c);
                    info = h5info(imsFn, g);
                    testCase.verifyTrue(any(strcmp({info.Datasets.Name}, 'Data')), sprintf('%s has no Data.', g));
                    % the histogram range covers the channel's intensities,
                    % which tells the channels and time points apart
                    testCase.verifyEqual(str2double(char(h5readatt(imsFn, g, 'HistogramMax')')), ...
                        maxVals(t + 1, c + 1), 'RelTol', 1e-6);
                end
            end
            timeInfo = '/DataSetInfo/TimeInfo';
            testCase.verifyEqual(str2double(char(h5readatt(imsFn, timeInfo, 'DatasetTimePoints')')), 2);
            testCase.verifyTrue(exist([dataPath, 'imaris/parameters.json'], 'file') == 2);
            % the channels are named after their patterns (Parallel_Imaris_Writer
            % 1.2.0; 1.1.0 named them "First channel", "Second channel", ...)
            testCase.verifyEqual(ImarisConversionTest.attributeText(imsFn, '/DataSetInfo/Channel 0', 'Name'), 'CamA');
            testCase.verifyEqual(ImarisConversionTest.attributeText(imsFn, '/DataSetInfo/Channel 1', 'Name'), 'CamB');
        end

        function converterArgumentsHaveNoSpaces(testCase)
            % c9f2f9c regression: num2str pads numbers of different widths
            % with spaces ([8, 8, 16] became '8, 8,16,'), which split the
            % converter's -b/-v arguments. The command is captured with a
            % framework spy instead of running the converter.
            dataPath = testCase.writeTimeSeries();
            spy = testCase.applyFixture(pktest.FrameworkSpyFixture);

            XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'pixelSizes', [0.108, 0.108, 10.5], 'blockSize', [8, 8, 128], 'parseCluster', false, ...
                'masterCompute', true, 'cpusPerTask', 2);

            calls = spy.getCalls();
            cmd = calls{1}.funcStrs{1};
            testCase.verifySubstring(cmd, ' -b 8,8,128, ');
            voxelArg = regexp(cmd, ' -v (\S+) ', 'tokens', 'once');
            testCase.assertNotEmpty(voxelArg, 'No -v argument in the converter command.');
            testCase.verifyEqual(str2double(strsplit(strip(voxelArg{1}, ','), ',')), [0.108, 0.108, 10.5], 'RelTol', 1e-12);
            testCase.verifySubstring(cmd, ' -P "CamA,CamB" ');
            % the channels get the converter's names, those of the patterns
            testCase.verifyFalse(contains(cmd, '--channel-names'));
            % the output is renamed only when the converter succeeds
            testCase.verifySubstring(cmd, ' && ');
        end

        function voxelSizesAreWritten(testCase)
            dataPath = testCase.writeTimeSeries();
            imsFn = testCase.convert(dataPath, 'tiff');
            g = '/DataSetInfo/Image';
            dims = cellfun(@(x) str2double(char(h5readatt(imsFn, g, x)')), {'X', 'Y', 'Z'});
            extMax = cellfun(@(x) str2double(char(h5readatt(imsFn, g, x)')), {'ExtMax0', 'ExtMax1', 'ExtMax2'});
            extMin = cellfun(@(x) str2double(char(h5readatt(imsFn, g, x)')), {'ExtMin0', 'ExtMin1', 'ExtMin2'});
            testCase.verifyEqual((extMax - extMin) ./ dims, testCase.PixelSizes, 'RelTol', 1e-6);
        end

        function bboxCropsTheBoxOfTheDefinition(testCase, inputType)
            % inputBbox is 1-based and inclusive, the converter's -B 0-based and
            % end-exclusive: the crop started one row, column and slice late.
            % The first voxel of the box holds the maximum of the crop; the
            % voxels just before and just past the box hold larger values.
            % Tiff input (refused before Parallel_Imaris_Writer 1.2.0, which
            % read the tiff's rows as if they were as long as the box's) is
            % cropped as zarr input
            dataPath = testCase.createTempFolder();
            bbox = [2, 3, 4, 11, 12, 13];
            for c = {'CamA', 'CamB'}
                im = uint16(100 + randi(100, testCase.ImSize));
                im(bbox(1), bbox(2), bbox(3)) = 5000;
                im(bbox(1) - 1, bbox(2) - 1, bbox(3) - 1) = 6000;
                im(bbox(4) + 1, bbox(5) + 1, bbox(6) + 1) = 7000;
                if strcmp(inputType, 'zarr')
                    writezarr(im, [dataPath, sprintf(testCase.Fsn, 0, c{1}), '.zarr']);
                else
                    writetiff(im, [dataPath, sprintf(testCase.Fsn, 0, c{1}), '.tif']);
                end
            end
            XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'pixelSizes', testCase.PixelSizes, 'zarrFile', strcmp(inputType, 'zarr'), 'blockSize', [16, 16, 16], ...
                'inputBbox', bbox, 'parseCluster', false, 'masterCompute', true, 'cpusPerTask', 2);
            imsFn = [dataPath, 'imaris/', sprintf(testCase.Fsn, 0, 'CamA'), '.ims'];
            testCase.assertTrue(exist(imsFn, 'file') == 2, 'The Imaris file was not written.');
            g = '/DataSet/ResolutionLevel 0/TimePoint 0/Channel 0';
            testCase.verifyEqual(str2double(char(h5readatt(imsFn, g, 'HistogramMax')')), 5000, ...
                'The crop is not the box of inputBbox (1-based, inclusive).');
            sz = cellfun(@(x) str2double(char(h5readatt(imsFn, g, x)')), {'ImageSizeX', 'ImageSizeY', 'ImageSizeZ'});
            testCase.verifyEqual(sz, bbox(4 : 6) - bbox(1 : 3) + 1);
            hist = h5read(imsFn, [g, '/Histogram']);
            testCase.verifyEqual(sum(double(hist)), prod(bbox(4 : 6) - bbox(1 : 3) + 1));
        end

        function failedConversionIsAnError(testCase)
            % a conversion that fails (here a damaged zarr chunk, which
            % Parallel_Imaris_Writer 1.1.0 wrote as zeros) is an error, and
            % neither an output nor the framework's lock of the task
            % (<name>.tmp, which would hold a rerun for 3 minutes) is left.
            % One try (a config file with maxTrialNum 1): the framework tries
            % a failed local task 3 times, 3 minutes apart
            configFn = [testCase.createTempFolder(), 'one_try.json'];
            fid = fopen(configFn, 'w');
            fprintf(fid, '{"maxTrialNum": 1}');
            fclose(fid);
            dataPath = testCase.writeTimeSeries('zarr');
            zarrFn = [dataPath, sprintf(testCase.Fsn, 1, 'CamB'), '.zarr'];
            chunks = dir(zarrFn);
            chunks = chunks(~[chunks.isdir] & ~startsWith({chunks.name}, '.'));
            testCase.assertNotEmpty(chunks);
            fid = fopen([zarrFn, '/', chunks(1).name], 'w');
            fwrite(fid, uint8(1 : 200));
            fclose(fid);
            testCase.verifyError(@() XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'zarrFile', true, 'blockSize', [16, 16, 16], 'parseCluster', false, 'masterCompute', true, ...
                'cpusPerTask', 2, 'configFile', configFn), 'XR_imaris_conversion_data_wrapper:conversionFailed');
            ims = dir([dataPath, 'imaris/*.ims']);
            testCase.verifyEmpty(ims, 'An .ims file was left.');
            locks = dir([dataPath, 'imaris/*.tmp']);
            testCase.verifyEmpty(locks, 'The lock of the failed task was left.');
        end

        function upperCaseTiffExtensionsAreConverted(testCase)
            % Parallel_Imaris_Writer 1.2.0 takes .TIF and .TIFF (any case),
            % as the Python port's listing does
            dataPath = testCase.createTempFolder();
            exts = {'.TIF', '.TIFF'};
            for c = 1 : 2
                writetiff(uint16(100 + randi(100, testCase.ImSize)), ...
                    [dataPath, sprintf(testCase.Fsn, 0, testCase.Cams{c}), exts{c}]);
            end
            XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'pixelSizes', testCase.PixelSizes, 'blockSize', [16, 16, 16], 'parseCluster', false, ...
                'masterCompute', true, 'cpusPerTask', 2);
            imsFn = [dataPath, 'imaris/', sprintf(testCase.Fsn, 0, 'CamA'), '.ims'];
            testCase.assertTrue(exist(imsFn, 'file') == 2, 'The Imaris file was not written.');
            info = h5info(imsFn, '/DataSet/ResolutionLevel 0/TimePoint 0');
            testCase.verifyNumElements(info.Groups, 2);
        end

        function datasetWithoutFilesIsSkippedNotFailed(testCase)
            % a dataset with no files is skipped with a warning, and the
            % conversion of the others is not reported as failed
            dataPath = testCase.writeTimeSeries();
            emptyPath = testCase.createTempFolder();
            % the warning is read from the captured text, not lastwarn: on
            % Windows the fileattrib(..., 'g') of the other dataset's result
            % folder warns after it ('File user characters ignored on Windows');
            % the captured text wraps long warnings, so whitespace is collapsed
            warnState = warning('on', 'all');
            testCase.addTeardown(@() warning(warnState));
            convert = @() XR_imaris_conversion_data_wrapper({dataPath, emptyPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'blockSize', [16, 16, 16], 'parseCluster', false, 'masterCompute', true, 'cpusPerTask', 2); %#ok<NASGU>
            out = evalc('convert()');
            testCase.verifySubstring(regexprep(out, '\s+', ' '), 'does not contain any file');
            testCase.verifyTrue(exist([dataPath, 'imaris/', sprintf(testCase.Fsn, 0, 'CamA'), '.ims'], 'file') == 2, ...
                'The dataset with files was not converted.');
            testCase.verifyFalse(isfolder([emptyPath, 'imaris']), 'A result folder was made for the empty dataset.');
        end

        function classesTheConverterTakesAreConverted(testCase, inputType)
            % Parallel_Imaris_Writer 1.2.0 writes uint8, uint16, uint32
            % (tiff only here: writezarr has no uint32) and single data as
            % that class (1.1.0 wrote uint32 as float32)
            classes = {'uint8', 'uint32', 'single'};
            sizes = [1, 4, 4];
            types = {'H5T_INTEGER', 'H5T_INTEGER', 'H5T_FLOAT'};
            for i = 1 : numel(classes)
                if strcmp(inputType, 'zarr') && strcmp(classes{i}, 'uint32')
                    continue;
                end
                dataPath = testCase.createTempFolder();
                for c = 1 : 2
                    im = cast(randi(100, testCase.ImSize), classes{i});
                    im(1) = 150 + 10 * c;
                    fn = [dataPath, sprintf(testCase.Fsn, 0, testCase.Cams{c})];
                    if strcmp(inputType, 'zarr')
                        writezarr(im, [fn, '.zarr']);
                    else
                        writetiff(im, [fn, '.tif']);
                    end
                end
                imsFn = testCase.convert(dataPath, inputType);
                for c = 0 : 1
                    g = sprintf('/DataSet/ResolutionLevel 0/TimePoint 0/Channel %d', c);
                    info = h5info(imsFn, [g, '/Data']);
                    testCase.verifyEqual(info.Datatype.Class, types{i}, classes{i});
                    testCase.verifyEqual(info.Datatype.Size, sizes(i), classes{i});
                    % (the histogram of uint8 data spans 0-255; the range
                    % of float data is rounded outward)
                    histMax = 160 + 10 * c;
                    if strcmp(classes{i}, 'uint8')
                        histMax = 255;
                    end
                    testCase.verifyEqual(str2double(char(h5readatt(imsFn, g, 'HistogramMax')')), histMax, ...
                        'RelTol', 0.02, classes{i});
                end
            end
        end

        function zarrInput(testCase)
            dataPath = testCase.createTempFolder();
            for c = {'CamA', 'CamB'}
                writezarr(uint16(100 + randi(100, testCase.ImSize)), [dataPath, sprintf(testCase.Fsn, 0, c{1}), '.zarr']);
            end
            imsFn = testCase.convert(dataPath, 'zarr');
            info = h5info(imsFn, '/DataSet/ResolutionLevel 0/TimePoint 0');
            testCase.verifyNumElements(info.Groups, 2);
        end
    end

    methods (Test, TestTags = {'Unit'})
        function masterComputeIsPassedToTheFramework(testCase)
            % the wrapper took masterCompute but didn't pass it on, so with
            % false the master still converted (and a master job sized for
            % waiting ran out of memory)
            dataPath = testCase.writeTimeSeries();
            for mc = [false, true]
                spy = testCase.applyFixture(pktest.FrameworkSpyFixture);
                XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                    'parseCluster', false, 'masterCompute', mc, 'cpusPerTask', 2, 'overwrite', true);
                testCase.verifyEqual(spy.getOption(1, 'masterCompute'), mc);
            end
        end

        function filesOfDifferentSizesAreRejected(testCase)
            % the converter takes the size of the first file for every time
            % point and channel: a time point of another size is an error
            % (before any output), unless inputBbox crops all to one size
            dataPath = testCase.writeTimeSeries('zarr');
            writezarr(uint16(randi(100, testCase.ImSize + [0, 0, 4])), ...
                [dataPath, sprintf(testCase.Fsn, 2, 'CamA'), '.zarr']);
            spy = testCase.applyFixture(pktest.FrameworkSpyFixture);
            testCase.verifyError(@() XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'zarrFile', true, 'parseCluster', false, 'cpusPerTask', 2), 'XR_imaris_conversion_data_wrapper:sizeMismatch');
            testCase.verifyEmpty(spy.getCalls(), 'The converter ran.');
            testCase.verifyFalse(isfolder([dataPath, 'imaris']), 'An output folder was made.');
            % a bbox inside all of them
            XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'zarrFile', true, 'parseCluster', false, 'cpusPerTask', 2, 'inputBbox', [1, 1, 1, 10, 10, 10]);
            testCase.verifyNumElements(spy.getCalls(), 1);
            % a bbox past the size of the smaller files
            testCase.verifyError(@() XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'zarrFile', true, 'parseCluster', false, 'cpusPerTask', 2, 'inputBbox', [1, 1, 1, 10, 10, testCase.ImSize(3) + 1]), ...
                'XR_imaris_conversion_data_wrapper:sizeMismatch');
        end

        function classesTheConverterDoesNotTakeAreRefused(testCase)
            % Parallel_Imaris_Writer 1.2.0 converts uint8, uint16, uint32 and
            % single data of one class (1.1.0 wrote signed integers as
            % unsigned ones and failed on double data with exit code 0):
            % other classes, and files of two classes, are refused before
            % any output, as the Python port does
            cases = {'tiff', {'int8', 'int8'}, 'unsupportedClass'; 'tiff', {'int16', 'int16'}, 'unsupportedClass'; ...
                'tiff', {'int32', 'int32'}, 'unsupportedClass'; 'tiff', {'double', 'double'}, 'unsupportedClass'; ...
                'tiff', {'uint16', 'int16'}, 'unsupportedClass'; 'zarr', {'double', 'double'}, 'unsupportedClass'; ...
                'tiff', {'uint8', 'uint16'}, 'classMismatch'; 'zarr', {'uint16', 'single'}, 'classMismatch'};
            for i = 1 : size(cases, 1)
                classes = cases{i, 2};
                what = sprintf('%s: %s and %s', cases{i, 1}, classes{:});
                dataPath = testCase.createTempFolder();
                for c = 1 : 2
                    im = cast(randi(100, testCase.ImSize), classes{c});
                    fn = [dataPath, sprintf(testCase.Fsn, 0, testCase.Cams{c})];
                    if strcmp(cases{i, 1}, 'zarr')
                        writezarr(im, [fn, '.zarr']);
                    else
                        writetiff(im, [fn, '.tif']);
                    end
                end
                spy = testCase.applyFixture(pktest.FrameworkSpyFixture);
                testCase.verifyError(@() XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                    'zarrFile', strcmp(cases{i, 1}, 'zarr'), 'parseCluster', false, 'cpusPerTask', 2), ...
                    ['XR_imaris_conversion_data_wrapper:', cases{i, 3}], what);
                testCase.verifyEmpty(spy.getCalls(), [what, ': the converter ran.']);
                testCase.verifyFalse(isfolder([dataPath, 'imaris']), [what, ': an output folder was made.']);
            end
            % the message says what to do
            dataPath = testCase.createTempFolder();
            writetiff(int16(randi(100, testCase.ImSize)), [dataPath, sprintf(testCase.Fsn, 0, 'CamA'), '.tif']);
            testCase.verifyError(@() XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA'}, ...
                'parseCluster', false, 'cpusPerTask', 2), 'XR_imaris_conversion_data_wrapper:unsupportedClass');
            message = '';
            try
                XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA'}, 'parseCluster', false, 'cpusPerTask', 2);
            catch ME
                message = ME.message;
            end
            testCase.verifySubstring(message, 'is of class int16');
            testCase.verifySubstring(message, 'convert it to uint16 or single first');
        end

        function classesOfEveryTimePointAreChecked(testCase)
            % a later time point of another class (in the dataset's folder,
            % or in a second folder of the dataset) is refused before any
            % output
            for k = 1 : 3
                dataPath = testCase.writeTimeSeries();
                fn = [dataPath, sprintf(testCase.Fsn, 1, 'CamB'), '.tif'];
                folders = {dataPath};
                switch k
                    case 1
                        writetiff(int16(randi(100, testCase.ImSize)), fn);
                        id = 'unsupportedClass';
                    case 2
                        writetiff(uint8(randi(100, testCase.ImSize)), fn);
                        id = 'classMismatch';
                    case 3
                        % time point 2 in a second folder of the dataset
                        folder2 = testCase.createTempFolder();
                        writetiff(int16(randi(100, testCase.ImSize)), [folder2, sprintf(testCase.Fsn, 2, 'CamB'), '.tif']);
                        writetiff(uint16(randi(100, testCase.ImSize)), [folder2, sprintf(testCase.Fsn, 2, 'CamA'), '.tif']);
                        folders = {{dataPath, folder2}};
                        id = 'unsupportedClass';
                end
                spy = testCase.applyFixture(pktest.FrameworkSpyFixture);
                testCase.verifyError(@() XR_imaris_conversion_data_wrapper(folders, 'channelPatterns', {'CamA', 'CamB'}, ...
                    'parseCluster', false, 'cpusPerTask', 2), ['XR_imaris_conversion_data_wrapper:', id], sprintf('case %d', k));
                testCase.verifyEmpty(spy.getCalls(), sprintf('case %d: the converter ran.', k));
                testCase.verifyFalse(isfolder([dataPath, 'imaris']), sprintf('case %d: an output folder was made.', k));
            end
        end

        function noDatasetIsTouchedWhenOneIsRefused(testCase)
            % all datasets are checked before any result folder is made or
            % (with overwrite) cleared: a refused second dataset leaves the
            % first one's existing result as it was, and makes no folder
            for overwrite = [false, true]
                for existing = [false, true]
                    what = sprintf('overwrite %d, existing result %d', overwrite, existing);
                    ds1 = testCase.writeTimeSeries();
                    if existing
                        mkdir([ds1, 'imaris']);
                        fclose(fopen([ds1, 'imaris/old_result.ims'], 'w'));
                    end
                    ds2 = testCase.createTempFolder();
                    for c = 1 : 2
                        writetiff(int16(randi(100, testCase.ImSize)), [ds2, sprintf(testCase.Fsn, 0, testCase.Cams{c}), '.tif']);
                    end
                    spy = testCase.applyFixture(pktest.FrameworkSpyFixture);
                    testCase.verifyError(@() XR_imaris_conversion_data_wrapper({ds1, ds2}, 'channelPatterns', {'CamA', 'CamB'}, ...
                        'parseCluster', false, 'cpusPerTask', 2, 'overwrite', overwrite), ...
                        'XR_imaris_conversion_data_wrapper:unsupportedClass', what);
                    testCase.verifyEmpty(spy.getCalls(), [what, ': the converter ran.']);
                    testCase.verifyFalse(isfolder([ds2, 'imaris']), [what, ': a folder was made for the refused dataset.']);
                    if existing
                        testCase.verifyTrue(isfile([ds1, 'imaris/old_result.ims']), [what, ': the existing result was removed.']);
                        left = dir([ds1, 'imaris']);
                        testCase.verifyEqual(sort(setdiff({left.name}, {'.', '..'})), {'old_result.ims'}, what);
                    else
                        testCase.verifyFalse(isfolder([ds1, 'imaris']), [what, ': a folder was made for the first dataset.']);
                    end
                end
            end
        end

        function badBoxesAreRefused(testCase)
            % inputBbox is checked up front for every dataset, also one of a
            % single file: a box that is not 1 <= min <= max, and a box
            % outside the file
            dataPath = testCase.createTempFolder();
            writetiff(uint16(randi(100, testCase.ImSize)), [dataPath, sprintf(testCase.Fsn, 0, 'CamA'), '.tif']);
            boxes = {[0, 1, 1, 10, 10, 10], 'badBbox'; [5, 5, 5, 2, 2, 2], 'badBbox'; [1, 1, 1, 10, 10], 'badBbox'; ...
                [1.5, 1, 1, 10, 10, 10], 'badBbox'; [1, 1, 1, 10, 10, testCase.ImSize(3) + 1], 'sizeMismatch'};
            spy = testCase.applyFixture(pktest.FrameworkSpyFixture);
            for i = 1 : size(boxes, 1)
                testCase.verifyError(@() XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA'}, ...
                    'parseCluster', false, 'cpusPerTask', 2, 'inputBbox', boxes{i, 1}), ...
                    ['XR_imaris_conversion_data_wrapper:', boxes{i, 2}], mat2str(boxes{i, 1}));
            end
            testCase.verifyEmpty(spy.getCalls(), 'The converter ran.');
            testCase.verifyFalse(isfolder([dataPath, 'imaris']), 'An output folder was made.');
            % a box inside the file
            XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA'}, ...
                'parseCluster', false, 'cpusPerTask', 2, 'inputBbox', [1, 1, 1, 10, 10, testCase.ImSize(3)]);
            testCase.verifyNumElements(spy.getCalls(), 1);
        end

        function failedTasksAreErrors(testCase)
            % a conversion whose output is not written is an error: the
            % wrapper ignored the framework's result
            dataPath = testCase.writeTimeSeries();
            testCase.applyFixture(pktest.FrameworkSpyFixture([], false));
            testCase.verifyError(@() XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'parseCluster', false, 'cpusPerTask', 2), 'XR_imaris_conversion_data_wrapper:conversionFailed');
        end
    end

    methods (Test, TestTags = {'Integration'})
        function imageSizeIsNotPaddedToBlocks(testCase)
            % Parallel_Imaris_Writer before 1.2.0 recorded the image size
            % padded to multiples of blockSize (48 x 32 x 24 for a 40 x 32 x
            % 20 image with blockSize 16), and its histograms counted the
            % padding, so Imaris showed zero borders and a histogram minimum
            % of 0. The ImageSize attributes are the true size.
            dataPath = testCase.writeTimeSeries();
            imsFn = testCase.convert(dataPath, 'tiff');
            g = '/DataSet/ResolutionLevel 0/TimePoint 0/Channel 0';
            sz = cellfun(@(x) str2double(char(h5readatt(imsFn, g, x)')), {'ImageSizeX', 'ImageSizeY', 'ImageSizeZ'});
            % don't assume which of the first two axes Imaris calls X
            testCase.verifyEqual(sort(sz(1 : 2)), sort(testCase.ImSize(1 : 2)));
            testCase.verifyEqual(sz(3), testCase.ImSize(3));
            hist = h5read(imsFn, [g, '/Histogram']);
            testCase.verifyEqual(sum(double(hist)), prod(testCase.ImSize), 'The histogram counts padded voxels.');
        end
    end

    methods (Static, Access = private)
        function [txt] = attributeText(fn, group, name)
            % a text attribute of an .ims file as a row of characters (the
            % writer stores them as arrays of single characters)
            txt = reshape(char(h5readatt(fn, group, name)), 1, []);
        end
    end

    methods (Access = private)
        function [dataPath, maxVals] = writeTimeSeries(testCase, fileType)
            % two time points x two channels, with distinct intensity ranges
            % (maxima above 255, below which the histogram range is 0-256), as
            % tiff (default) or zarr files
            if nargin < 2
                fileType = 'tiff';
            end
            dataPath = testCase.createTempFolder();
            cams = {'CamA', 'CamB'};
            maxVals = zeros(2, 2);
            for t = 0 : 1
                for c = 1 : 2
                    offset = 1000 * t + 500 * (c - 1);
                    im = uint16(400 + offset + randi(100, testCase.ImSize));
                    im(1) = 500 + offset;
                    maxVals(t + 1, c) = 500 + offset;
                    if strcmp(fileType, 'zarr')
                        writezarr(im, [dataPath, sprintf(testCase.Fsn, t, cams{c}), '.zarr']);
                    else
                        writetiff(im, [dataPath, sprintf(testCase.Fsn, t, cams{c}), '.tif']);
                    end
                end
            end
        end

        function [imsFn] = convert(testCase, dataPath, inputType)
            XR_imaris_conversion_data_wrapper({dataPath}, 'channelPatterns', {'CamA', 'CamB'}, ...
                'pixelSizes', testCase.PixelSizes, 'zarrFile', strcmp(inputType, 'zarr'), 'blockSize', [16, 16, 16], ...
                'parseCluster', false, 'masterCompute', true, 'cpusPerTask', 2);
            imsFn = [dataPath, 'imaris/', sprintf(testCase.Fsn, 0, 'CamA'), '.ims'];
            testCase.assertTrue(exist(imsFn, 'file') == 2, 'The Imaris file was not written.');
            h5info(imsFn);
        end
    end
end
