classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_mni_conversion_parallel < matlab.unittest.TestCase
% TEST_MNI_CONVERSION_PARALLEL  convert_final_to_MNI_simnibs, SimNIBS method.
%
% A fake subject2mni (POSIX sh) sleeps 1 s, copies --in to <out stem>_MNI.nii.gz
% as SimNIBS does, and records --interpolation_order next to the input; an input whose name
% contains 'fail' exits 3 without output. Checks: every volume converted and
% renamed, per-input interpolation orders, conversions overlap in time
% (MaxParallel 1 as the negative control), and a failure still fails the
% call and names only the failed volume. Conversions go through a temporary
% name: none is left behind, and a failed call leaves existing outputs as they were.
%
% Run with:   results = runtests('tests/test_mni_conversion_parallel.m');

    properties
        TmpDir = ''
        Params = struct()
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.assumeFalse(ispc, 'The fake subject2mni is a POSIX sh script.');
            tc.TmpDir = tempname;
            mkdir(fullfile(tc.TmpDir, 'bin'));
            mkdir(fullfile(tc.TmpDir, 'm2m'));
            fake = fullfile(tc.TmpDir, 'bin', 'subject2mni');
            fid = fopen(fake, 'w');
            fprintf(fid, '%s\n', '#!/bin/sh', ...
                'while [ $# -gt 1 ]; do', ...
                '  case "$1" in --in) in=$2;; --out) out=$2;; --interpolation_order) ord=$2;; esac', ...
                '  shift 2', ...
                'done', ...
                'case "$in" in *fail*) echo "fake failure for $in"; exit 3;; esac', ...
                'sleep 1', ...
                'stem=${out%.nii.gz}', ...
                'cp "$in" "${stem}_MNI.nii.gz"', ...
                'echo "$ord" > "${in%.nii.gz}.order"');
            fclose(fid);
            fileattrib(fake, '+x');
            tc.Params = struct('startup', struct('simnibs_bin_path', fullfile(tc.TmpDir, 'bin')));
            tc.addTeardown(@() rmdir(tc.TmpDir, 's'));
        end
    end

    methods (Test)
        function every_volume_converted_with_its_order(tc)
            [in, out] = tc.volumes({'Itp', 'Ipa', 'mask3', 'mask6'});
            convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, tc.Params, ...
                'interpolation_order', [1 1 0 0], 'MaxParallel', 4);
            expected = {'1', '1', '0', '0'};
            for k = 1:numel(out)
                tc.verifyTrue(isfile(out{k}), sprintf('%s not written', out{k}));
                tc.verifyFalse(isfile(strrep(out{k}, '.nii.gz', '_MNI.nii.gz')), ...
                    'SimNIBS name must be renamed to the requested path');
                order = strtrim(fileread(strrep(in{k}, '.nii.gz', '.order')));
                tc.verifyEqual(order, expected{k}, sprintf('interpolation order of volume %d', k));
            end
        end

        function scalar_order_applies_to_all(tc)
            [in, out] = tc.volumes({'a', 'b'});
            convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, tc.Params, ...
                'interpolation_order', 0);
            for k = 1:numel(out)
                tc.verifyEqual(strtrim(fileread(strrep(in{k}, '.nii.gz', '.order'))), '0');
            end
        end

        function conversions_overlap_in_time(tc)
            [in, out] = tc.volumes({'v1', 'v2', 'v3', 'v4'});
            t0 = tic;
            convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, tc.Params, 'MaxParallel', 4);
            parallel_s = toc(t0);
            tc.verifyLessThan(parallel_s, 3, 'four 1-s conversions with MaxParallel 4 must overlap');
            % negative control: one at a time takes at least the four sleeps
            [in, out] = tc.volumes({'w1', 'w2', 'w3', 'w4'});
            t0 = tic;
            convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, tc.Params, 'MaxParallel', 1);
            tc.verifyGreaterThanOrEqual(toc(t0), 4, 'MaxParallel 1 must run one at a time');
        end

        function waves_larger_than_max_parallel_all_finish(tc)
            [in, out] = tc.volumes({'x1', 'x2', 'x3', 'x4', 'x5'});
            convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, tc.Params, 'MaxParallel', 2);
            tc.verifyTrue(all(cellfun(@isfile, out)), 'every wave must be waited for');
        end

        function failure_fails_and_names_only_that_volume(tc)
            [in, out] = tc.volumes({'ok1', 'fail_me', 'ok2'});
            try
                convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, tc.Params, 'MaxParallel', 3);
                tc.verifyFail('a failed conversion must raise PRESTUS:MNIConversionFailed');
            catch ME
                tc.verifyEqual(ME.identifier, 'PRESTUS:MNIConversionFailed');
                tc.verifySubstring(ME.message, '1 of 3');
                tc.verifySubstring(ME.message, 'fail_me');
                tc.verifySubstring(ME.message, 'exit 3');
                tc.verifySubstring(ME.message, 'fake failure');
                tc.verifyFalse(contains(ME.message, 'ok1'), 'successful volumes are not listed');
            end
        end

        function no_temporary_files_left(tc)
            [in, out] = tc.volumes({'t1', 't2', 't3'});
            convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, tc.Params, 'MaxParallel', 3);
            tc.verifyEmpty(dir(fullfile(tc.TmpDir, '*_tmp*')), 'temporary conversion files remain');
            for k = 1:numel(out)
                tc.verifyEqual(fileread(out{k}), sprintf('t%d', k));
            end
        end

        function failure_keeps_existing_outputs(tc)
            % negative control: a failed call renames nothing onto the outputs
            [in, out] = tc.volumes({'keep1', 'fail_x'});
            fid = fopen(out{1}, 'w'); fprintf(fid, 'previous'); fclose(fid);
            tc.verifyError(@() convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, ...
                tc.Params, 'MaxParallel', 2), 'PRESTUS:MNIConversionFailed');
            tc.verifyEqual(fileread(out{1}), 'previous');
            tc.verifyEmpty(dir(fullfile(tc.TmpDir, '*_tmp*')), 'temporary conversion files remain');
        end

        function missing_program_fails(tc)
            [in, out] = tc.volumes({'m1', 'm2'});
            p = tc.Params;
            p.startup.simnibs_bin_path = fullfile(tc.TmpDir, 'm2m');   % no subject2mni there
            tc.verifyError(@() convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, p), ...
                'PRESTUS:MNIConversionFailed');
        end

        function order_length_must_match(tc)
            [in, out] = tc.volumes({'o1', 'o2', 'o3'});
            tc.verifyError(@() convert_final_to_MNI_simnibs(in, fullfile(tc.TmpDir, 'm2m'), out, ...
                tc.Params, 'interpolation_order', [1 0]), 'PRESTUS:BadInterpolationOrder');
        end
    end

    methods
        function [in, out] = volumes(tc, names)
            in = cell(1, numel(names));
            out = cell(1, numel(names));
            for k = 1:numel(names)
                in{k} = fullfile(tc.TmpDir, sprintf('sub-001_T1w_%s.nii.gz', names{k}));
                fid = fopen(in{k}, 'w'); fprintf(fid, '%s', names{k}); fclose(fid);
                out{k} = fullfile(tc.TmpDir, sprintf('sub-001_MNI_%s.nii.gz', names{k}));
            end
        end
    end
end
