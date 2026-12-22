classdef test_v062_fixes < matlab.unittest.TestCase
% TEST_V062_FIXES  v0.6.2 fixes: io.output_affix kept when read from YAML, no consent
% prompt under matlab -batch, pseudo-CT tool paths read as strings, the CSF-based crop by moving maxima, and the rubber-wrap
% fill without its unused balloon.
%
%   Run with:   results = runtests('tests/test_v062_fixes.m');
%   (paths as in run_all_tests: functions/, config/, external/)

    properties
        TmpDir
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.TmpDir = tempname;
            mkdir(tc.TmpDir);
            tc.addTeardown(@() rmdir(tc.TmpDir, 's'));
        end
    end

    methods (Test)

        function test_pct_bin_paths_from_yaml_strings(tc)
            % yaml.loadFile returns text as string scalars and lists as string
            % arrays. Building the command must not stop on them; an unsupported
            % platform then ends with its own error, before anything runs.
            for modules = {[], "fsl/6.0.7", ["fsl/6.0.7", "ants/2.5.3"]}
                p = struct();
                p.subject_id = 9;
                p.platform = 'unsupported';
                p.path.seg = fullfile(tc.TmpDir, 'simnibs');
                p.path.pct = fullfile(tc.TmpDir, 'pct');
                if ~isfolder(p.path.seg); mkdir(p.path.seg); end
                p.startup.matlab_bin_path = "/opt/matlab/bin/matlab";
                p.startup.fsl_bin_path = "/opt/fsl/bin";
                p.startup.ants_bin_path = "/opt/ants/bin";
                p.startup.simnibs_bin_path = "/opt/simnibs/bin";
                p.startup.modules_to_load = modules{1};
                try
                    evalc('pct_create_pCT_run(p)');
                    tc.verifyFail('an unsupported platform must stop');
                catch ME
                    tc.verifySubstring(ME.message, 'is not supported for automatic pseudoCT generation', ...
                        sprintf('modules_to_load with %d entries: %s', numel(modules{1}), ME.message));
                end
            end
        end

        function test_output_affix_from_yaml_file(tc)
            % An affix set in a config file was dropped: yaml.loadFile returns text
            % as a string scalar, and load_parameters kept only char.
            f = fullfile(tc.TmpDir, 'config_affix.yaml');
            fid = fopen(f, 'w');
            fprintf(fid, 'io:\n  output_affix: _R_run-01\nsimulation:\n  debug: 0\n  interactive: 0\n');
            fclose(fid);
            raw = yaml.loadFile(f, "ConvertToArray", true);
            tc.assertClass(raw.io.output_affix, 'string', ...
                'precondition: yaml.loadFile returns the affix as a string');
            ws = warning('off', 'prestus:toolboxDefault');
            tc.addTeardown(@() warning(ws));
            p = load_parameters('config_affix.yaml', tc.TmpDir);
            tc.verifyEqual(p.io.output_affix, '_desc-R_run-01');
        end

        function test_output_affix_string_from_struct(tc)
            % A string scalar passed in a struct is kept as well; an empty value
            % still becomes ''.
            ws = warning('off', 'prestus:toolboxDefault');
            tc.addTeardown(@() warning(ws));
            override = struct();
            override.simulation.interactive = 0;
            override.io.output_affix = "run_01";
            p = load_parameters(override);
            tc.verifyEqual(p.io.output_affix, '_desc-run_01');
            override.io.output_affix = [];
            p = load_parameters(override);
            tc.verifyEqual(p.io.output_affix, '');
        end

        function test_telemetry_no_prompt_under_batch(tc)
            % Under matlab -batch, input() raises MissingRequiredCapability. A first
            % run in a session that can show figures reached it and stopped. Stubs:
            % feature('ShowFigureWindows') returns true, and prefdir_prestus points
            % to an empty folder (no recorded decision).
            tc.assumeTrue(batchStartupOptionUsed, 'runs under matlab -batch only');
            stub = fullfile(tc.TmpDir, 'stub');
            mkdir(stub);
            home = fullfile(tc.TmpDir, 'prestus_home');
            write_file(fullfile(stub, 'prefdir_prestus.m'), sprintf([ ...
                'function d = prefdir_prestus()\n' ...
                '    d = ''%s'';\n' ...
                '    if ~isfolder(d); mkdir(d); end\n' ...
                'end\n'], home));
            write_file(fullfile(stub, 'feature.m'), sprintf([ ...
                'function varargout = feature(name, varargin)\n' ...
                '    if strcmpi(name, ''ShowFigureWindows'')\n' ...
                '        varargout{1} = true;\n' ...
                '    elseif nargout == 0\n' ...
                '        builtin(''feature'', name, varargin{:});\n' ...
                '    else\n' ...
                '        [varargout{1:nargout}] = builtin(''feature'', name, varargin{:});\n' ...
                '    end\n' ...
                'end\n']));
            ws = warning('off', 'MATLAB:dispatcher:nameConflict');
            addpath(stub, '-begin');
            tc.addTeardown(@() warning(ws));
            tc.addTeardown(@() rmpath(stub));
            tc.assertTrue(logical(feature('ShowFigureWindows')), 'precondition: feature stub active');
            tc.assertEqual(which('prefdir_prestus'), fullfile(stub, 'prefdir_prestus.m'), ...
                'precondition: prefdir_prestus stub active');
            try
                evalc('telemetry_setup()');
            catch ME
                tc.verifyFail(sprintf('telemetry_setup stopped: %s | %s', ME.identifier, ME.message));
            end
            tc.verifyFalse(isfile(fullfile(home, 'telemetry.json')), 'no decision recorded');
        end

        function test_csf_crop_matches_box_convolution(tc)
            % The moving maxima give the voxels of v0.6.1's convn with a solid
            % k x k x k cube ('same'), for odd and even k, in 3D and 2D.
            rng(7);
            labels = charm_seg_labels();
            for k = [1 2 3 4 5 8 9]
                for dims = {[21 18 15], [19 16]}
                    sz = dims{1};
                    seg = randi([0 5], sz);
                    seg(rand(sz) > 0.03 & seg == labels.csf) = 0;     % sparse CSF
                    masks = randi([1 4], sz);
                    p = csf_params(k);
                    got = preproc_crop_eCSF(p, masks, seg, [1 1 1]);
                    se = ones(k, k, k, 'logical');
                    keep = convn(logical(seg == labels.csf), se, 'same') > 0;
                    want = masks;
                    want(~keep) = find(strcmp(fieldnames(p.medium_properties), 'water'));
                    tc.verifyEqual(got, want, sprintf('k = %d, size %s', k, mat2str(sz)));
                end
            end
        end

        function test_rubber_wrap_result_unchanged(tc)
            % Layered head (brain, skull, skin): the fill adds the one-voxel gaps
            % along z to the largest skull component, as in v0.6.1, and drops a
            % separate skull fragment.
            [p, skull, masks, seg] = shell_head(tc.TmpDir);
            got = skull_rubber_wrap(p, skull, masks, seg);

            CC = bwconncomp_3d(skull, 26);
            [~, iBig] = max(cellfun(@numel, CC.PixelIdxList));
            B0 = false(size(skull));
            B0(CC.PixelIdxList{iBig}) = true;
            BWm1 = circshift(B0, [0 0 1]);  BWm1(:,:,1) = false;
            BWp1 = circshift(B0, [0 0 -1]); BWp1(:,:,end) = false;
            want = B0 | (~B0 & BWm1 & BWp1);

            tc.verifyEqual(got, want);
            tc.verifyGreaterThan(nnz(want & ~B0), 0, 'the fixture has a z-gap to fill');
            tc.verifyFalse(any(got(2:3, 2:3, 2:3), 'all'), 'the fragment is dropped');
        end
    end
end

function p = csf_params(k)
    p = struct();
    p.grid.resolution_mm = 0.5;
    p.headmodel.csf_expansion = k * 0.5;      % ceil(csf_expansion / resolution) = k
    p.medium_properties = struct('water', 1, 'skin', 2, 'skull', 3, 'brain', 4);
    p.simulation.debug = 0;
end

function [p, skull, masks, seg] = shell_head(tmp)
    % Concentric shells on a 41^3 grid: brain (r < 10), skull (11..14) with a
    % one-voxel slit across z = 21, skin (14..17); a skull fragment in a corner.
    n = 41; c = 21;
    [x, y, z] = ndgrid(1:n);
    r = sqrt((x - c).^2 + (y - c).^2 + (z - c).^2);
    names = {'water', 'skin', 'skull', 'brain'};
    p = struct();
    for i = 1:numel(names)
        p.medium_properties.(names{i}) = i;
    end
    p.layers = struct('brain', 4, 'skull', 3, 'skin', 2);
    masks = ones(n, n, n);
    masks(r >= 14 & r < 17) = 2;
    masks(r >= 11 & r < 14) = 3;
    masks(r < 10) = 4;
    masks(z == c & x > c & masks == 3) = 1;   % slit: skull missing in one z plane
    skull = masks == 3;
    skull(2:3, 2:3, 2:3) = true;             % fragment
    labels = charm_seg_labels();
    seg = zeros(n, n, n);
    seg(masks == 4) = labels.gm;
    seg(r >= 10 & r < 11) = labels.csf;
    seg(masks == 3) = labels.skull;
    seg(masks == 2) = labels.skin;
    p.path.seg = tmp;
    p.path.t1_pattern = 'T1.nii';
    niftiwrite(single(masks), fullfile(tmp, 'T1.nii'));
    p.headmodel.skull_wrap_radius = 3;
    p.headmodel.skull_wrap_visualize = 0;
    p.simulation.debug = 0;
    p.io.output_affix = '';
end

function write_file(f, txt)
    fid = fopen(f, 'w');
    fprintf(fid, '%s', txt);
    fclose(fid);
end
