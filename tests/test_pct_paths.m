classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_pct_paths < matlab.unittest.TestCase
% TEST_PCT_PATHS  Pseudo-CT location: GET_PCT_DIR and FIND_PSEUDOCT_DIR.
%
% The pseudo-CT goes to <path.pct>/sub-NNN, or <parent of path.seg>/pct/sub-NNN
% when path.pct is empty, never into the SimNIBS m2m folder. A pseudo-CT that
% older versions wrote into m2m_sub-NNN is still found, with a warning.
%
% Run with:   results = runtests('tests/test_pct_paths.m');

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
        function test_default_is_next_to_seg(tc)
            p = base_params(tc.TmpDir);
            tc.verifyEqual(get_pct_dir(p), fullfile(tc.TmpDir, 'pct', 'sub-009'));
            p.path.seg = [p.path.seg filesep];        % trailing separator
            tc.verifyEqual(get_pct_dir(p), fullfile(tc.TmpDir, 'pct', 'sub-009'));
        end

        function test_path_pct_wins(tc)
            p = base_params(tc.TmpDir);
            p.path.pct = fullfile(tc.TmpDir, 'pct_kosciessa');
            tc.verifyEqual(get_pct_dir(p), fullfile(tc.TmpDir, 'pct_kosciessa', 'sub-009'));
        end

        function test_missing_paths_error(tc)
            p = struct('subject_id', 9, 'path', struct());
            tc.verifyError(@() get_pct_dir(p), 'get_pct_dir:missingPath');
        end

        function test_find_new_location(tc)
            p = base_params(tc.TmpDir);
            touch(fullfile(get_pct_dir(p), 'pseudoCT.nii.gz'));
            tc.verifyEqual(tc.verifyWarningFree(@() find_pseudoct_dir(p)), get_pct_dir(p));
        end

        function test_find_legacy_m2m_location_warns(tc)
            p = base_params(tc.TmpDir);
            legacy = fullfile(p.path.seg, 'm2m_sub-009');
            touch(fullfile(legacy, 'pseudoCT.nii.gz'));
            tc.verifyWarning(@() find_pseudoct_dir(p), 'PRESTUS:pct:legacyLocation');
            w = warning('off', 'PRESTUS:pct:legacyLocation');
            tc.addTeardown(@() warning(w));
            tc.verifyEqual(find_pseudoct_dir(p), legacy);
            % The new location wins once the file exists there
            touch(fullfile(get_pct_dir(p), 'pseudoCT.nii.gz'));
            tc.verifyEqual(find_pseudoct_dir(p), get_pct_dir(p));
        end

        function test_find_none(tc)
            p = base_params(tc.TmpDir);
            tc.verifyEqual(find_pseudoct_dir(p), '');
        end

        function test_missing_output_names_this_job(tc)
            % SLURM job that produces no pseudoCT.nii.gz: the error names
            % this subject's job. sbatch, the wait, and the signature are
            % stubbed; nothing is submitted.
            stubs = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            write_function(stubs, 'run_command', ...
                'function [status, out] = run_command(varargin)', 'status = 0; out = sprintf(''4242\n'');');
            write_function(stubs, 'hpc_wait_for_completion', 'function hpc_wait_for_completion(varargin)', '');
            write_function(stubs, 'pct_signature', 'function [sig, m, ute, skull] = pct_signature(varargin)', ...
                ['sig = struct(); m = ''kosciessa''; ute = struct(''invert'', 0, ''normalisation'', ' ...
                 '''soft_tissue_peak'', ''percentile'', 95, ''peak_distance'', 50); ' ...
                 'skull = struct(''air_touching_bone'', ''air'', ''bone_floor'', 1, ''smoothing_sigma_mm'', 0.5);']);
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(stubs));
            rehash;
            for sid = [9 12]
                p = base_params(tc.TmpDir);
                p.subject_id = sid;
                p.platform = 'slurm';
                p.startup.matlab_bin_path = '/opt/matlab/bin/matlab';
                try
                    evalc('pct_create_pCT_run(p)');
                    tc.verifyFail('no error although pseudoCT.nii.gz is missing');
                catch ME
                    tc.verifySubstring(ME.message, sprintf('check the pct-%03d job log', sid));
                end
            end
        end

        function test_bin_paths_from_yaml_strings(tc)
            % yaml.loadFile returns text as string scalars. The startup.*_bin_path
            % values must reach PATH on every platform; strjoin used to reject the
            % cell of strings (MATLAB:strjoin:InvalidCellType, v0.6.1). The local
            % command and the job scripts are captured; nothing runs or is submitted.
            stubs = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            capture = fullfile(stubs, 'local_call.txt');
            write_function(stubs, 'run_shell_script', ...
                'function [status, out] = run_shell_script(cmd)', ...
                ['fid = fopen(''' strrep(capture, '''', '''''') ''', ''w''); ' ...
                 'fprintf(fid, ''%s'', cmd); fclose(fid); status = 0; out = '''';']);
            write_function(stubs, 'run_command', ...
                'function [status, out] = run_command(varargin)', 'status = 0; out = sprintf(''4242\n'');');
            write_function(stubs, 'hpc_wait_for_completion', 'function hpc_wait_for_completion(varargin)', '');
            write_function(stubs, 'write_sidecar', 'function p = write_sidecar(varargin)', 'p = '''';');
            write_function(stubs, 'pct_signature', 'function [sig, m, ute, skull] = pct_signature(varargin)', ...
                ['sig = struct(''skull_mapping'', ''kosciessa''); m = ''kosciessa''; ute = struct(''invert'', 0, ' ...
                 '''normalisation'', ''soft_tissue_peak'', ''percentile'', 95, ''peak_distance'', 50); ' ...
                 'skull = struct(''air_touching_bone'', ''air'', ''bone_floor'', 1, ''smoothing_sigma_mm'', 0.5);']);
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(stubs));
            rehash;
            % quoted as the launcher quotes it (single quotes on POSIX, double on Windows)
            expected = ['export PATH=' shell_quote_arg('/opt/fsl/bin:/opt/ants/bin:/opt/simnibs/bin') ':"$PATH"'];
            for platform = {'matlab', 'slurm', 'qsub'}
                p = base_params(fullfile(tc.TmpDir, platform{1}));
                p.platform = platform{1};
                p.startup.matlab_bin_path = "/opt/matlab/bin/matlab";
                p.startup.fsl_bin_path = "/opt/fsl/bin";
                p.startup.ants_bin_path = "/opt/ants/bin";
                p.startup.simnibs_bin_path = "/opt/simnibs/bin";
                p.startup.modules_to_load = [];
                try
                    evalc('pct_create_pCT_run(p)');
                catch ME
                    % HPC runs stop afterwards: the stubbed job writes no pseudoCT
                    tc.verifyNotEqual(ME.identifier, 'MATLAB:strjoin:InvalidCellType', platform{1});
                end
                if strcmp(platform{1}, 'matlab')
                    tc.verifySubstring(fileread(capture), expected, platform{1});
                else
                    scripts = dir(fullfile(get_pct_dir(p), 'log_hpc', '*.sh'));
                    tc.assertNumElements(scripts, 1, platform{1});
                    tc.verifySubstring(fileread(fullfile(scripts(1).folder, scripts(1).name)), ...
                        expected, platform{1});
                end
            end
        end
    end
end

function write_function(folder, name, signature, body)
    fid = fopen(fullfile(folder, [name '.m']), 'w');
    fprintf(fid, '%s\n', signature, body, 'end');
    fclose(fid);
end

function p = base_params(root)
    p = struct();
    p.subject_id = 9;
    p.path.seg = fullfile(root, 'simnibs');
    p.path.pct = '';
end

function touch(f)
    if ~isfolder(fileparts(f)); mkdir(fileparts(f)); end
    fclose(fopen(f, 'w'));
end
