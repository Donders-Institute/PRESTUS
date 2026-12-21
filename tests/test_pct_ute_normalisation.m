classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_pct_ute_normalisation < matlab.unittest.TestCase
% TEST_PCT_UTE_NORMALISATION  UTE normalisation rules, inversion, and the pseudo-CT signature.
%
% Synthetic UTE and tissue labels with a known reference intensity for each
% pct.ute_normalisation rule, including the voxels each rule must ignore;
% pct_ute_invert on a scaled NIfTI; and pct_signature, which records no
% UTE fields at the UTE defaults.
% Pure logic.
%
%   results = runtests('tests/test_pct_ute_normalisation.m');

    properties
        Dir
    end

    properties (TestParameter)
        method = {'soft_tissue_peak', 'head_histogram_peak', 'image_histogram_peaks', 'brain_percentile'}
    end

    methods (TestMethodSetup)
        function make_dir(tc)
            tc.Dir = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
        end
    end

    methods (Test)
        function test_every_rule_writes_its_value(tc, method)
            % Every rule returns a positive divisor and writes it for the shell script
            rng(2);
            labels = repmat([1 2 3 5 7 8 9 0], 1, 1000);
            ute = 400 + 20 * randn(size(labels));
            ute(labels == 0) = 5 + abs(randn(1, nnz(labels == 0)));
            ute(labels == 7 | labels == 8) = 150;
            [m2m, pct] = write_case(tc, ute, labels);
            value = run_rule(m2m, pct, method);
            tc.verifyGreaterThan(value, 0);
            written = str2double(strtrim(fileread(fullfile(pct, 'pCT_ute_norm_value.txt'))));
            tc.verifyEqual(written, value, 'AbsTol', 1e-6);
        end

        function test_soft_tissue_peak_matches_pct_soft_tissue_peak(tc)
            % The default rule is the existing peak, rounded as before (pseudo-CTs unchanged)
            rng(1);
            labels = repmat([1 2], 1, 4000);
            ute = exp(5 + 0.05 * randn(size(labels)));
            [m2m, pct] = write_case(tc, ute, labels);
            value = run_rule(m2m, pct, 'soft_tissue_peak');
            evalc('peak = pct_soft_tissue_peak(m2m, pct);'); close all
            tc.verifyEqual(value, round(double(peak), 2), 'AbsTol', 1e-9);
        end

        function test_head_histogram_peak_ignores_bone_and_air(tc)
            labels = [ones(1, 3000) * 5, ones(1, 5000) * 7, zeros(1, 9000)];
            ute = [linspace(390, 410, 3000), 100 * ones(1, 5000), 2 * ones(1, 9000)];
            ute(1:1500) = 400;                                   % soft-tissue mode
            [m2m, pct] = write_case(tc, ute, labels);
            value = run_rule(m2m, pct, 'head_histogram_peak');
            x = ute(labels == 5);
            e = linspace(min(x), max(x), 101);
            c = histcounts(x, e); [~, k] = max(c);
            tc.verifyEqual(value, (e(k) + e(k + 1)) / 2, 'AbsTol', 1e-9);
            tc.verifyLessThan(abs(value - 400), 1);
        end

        function test_image_histogram_peaks_spacing(tc)
            % Peaks at 10, 400, 430, 800 (counts 2000, 3000, 2500, 1000):
            % 50 apart -> 430 is suppressed by 400, top two 400 and 10 -> 400;
            % 10 apart -> top two 400 and 430 -> the right-most, 430
            ute = [zeros(1, 9000), 10 * ones(1, 2000), 400 * ones(1, 3000), ...
                   430 * ones(1, 2500), 800 * ones(1, 1000)] + 0.3;   % truncated to integers
            labels = [zeros(1, 9000), 5 * ones(1, 2000), 2 * ones(1, 6500)];  % background, scalp, brain
            [m2m, pct] = write_case(tc, ute, labels);
            tc.verifyEqual(run_rule(m2m, pct, 'image_histogram_peaks', 95, 50), 400);
            tc.verifyEqual(run_rule(m2m, pct, 'image_histogram_peaks', 95, 10), 430);
        end

        function test_image_histogram_peaks_needs_raw_range(tc)
            ute = [0, 70000, 400 * ones(1, 100)];
            [m2m, pct] = write_case(tc, ute, ones(size(ute)));
            tc.verifyError(@() run_rule(m2m, pct, 'image_histogram_peaks'), 'prestus:pct:normalisationRange');
        end

        function test_brain_percentile_is_numpy_linear(tc)
            % brain and CSF labels 1, 2, 3, 9 hold 1..100; numpy.percentile(1:100, 95) = 95.05
            labels = [repmat([1 2 3 9], 1, 25), 5 * ones(1, 100), 7 * ones(1, 100)];
            ute = [1:100, 1000 * ones(1, 100), 5000 * ones(1, 100)];
            [m2m, pct] = write_case(tc, ute, labels);
            tc.verifyEqual(run_rule(m2m, pct, 'brain_percentile', 95), 95.05, 'AbsTol', 1e-9);
            tc.verifyEqual(run_rule(m2m, pct, 'brain_percentile', 50), 50.5, 'AbsTol', 1e-9);
        end

        function test_implausible_divisor_stops(tc, method)
            % Every rule: a divisor far from grey/white matter stops the run. The image has
            % grey/white matter at 400 but the rule's reference tissue elsewhere (x 0.05 or x 20)
            rng(3);
            for scale = [0.05 20]
                labels = [ones(1, 2000), 2 * ones(1, 2000), 3 * ones(1, 4000), 5 * ones(1, 8000), 0 * ones(1, 20000)];
                ute = [400 + randn(1, 4000), 400 * scale + randn(1, 4000), 400 * scale + randn(1, 8000), ...
                       2 + abs(randn(1, 20000))];
                [m2m, pct] = write_case(tc, ute, labels);
                switch method
                    case 'soft_tissue_peak'      % reads grey/white matter itself: cannot be off
                        tc.verifyGreaterThan(run_rule(m2m, pct, method), 0);
                    case 'image_histogram_peaks' % head only: GM/WM 400 and CSF/soft tissue 400 x scale
                        if scale > 1
                            tc.verifyError(@() run_rule(m2m, pct, method), 'prestus:pct:normalisationImplausible');
                        end
                    case 'head_histogram_peak'   % mode of non-bone head voxels: soft tissue at 400 x scale
                        tc.verifyError(@() run_rule(m2m, pct, method), 'prestus:pct:normalisationImplausible');
                    case 'brain_percentile'      % p95 of brain + CSF: CSF at 400 x scale dominates when larger
                        if scale > 1
                            tc.verifyError(@() run_rule(m2m, pct, method), 'prestus:pct:normalisationImplausible');
                        end
                end
            end
        end

        function test_image_histogram_peaks_masks_background(tc)
            % sub-009 and sub-101: PETRA background is noise, not zero; on the whole
            % image the two largest peaks were background (divisor 278, brain about
            % 9400). With the head mask the rule finds brain.
            rng(4);
            labels = [ones(1, 3000), 2 * ones(1, 3000), zeros(1, 40000)];
            ute = [8900 + 30 * randn(1, 6000), 100 * ones(1, 1000), 180 * ones(1, 20000), 278 * ones(1, 19000)];
            [m2m, pct] = write_case(tc, ute, labels);
            tc.verifyLessThan(abs(run_rule(m2m, pct, 'image_histogram_peaks') / 8900 - 1), 0.02);
            labels(labels == 0) = 5;                                   % negative control: the same noise
            [m2m, pct] = write_case(tc, ute, labels);                 % inside the head -> guard stops
            tc.verifyError(@() run_rule(m2m, pct, 'image_histogram_peaks'), 'prestus:pct:normalisationImplausible');
        end

        function test_unknown_rule_errors(tc)
            [m2m, pct] = write_case(tc, ones(1, 8), ones(1, 8));
            tc.verifyError(@() run_rule(m2m, pct, 'median'), 'MATLAB:validators:mustBeMember');
        end

        function test_invert_applies_header_scaling(tc)
            % stored int16 0..10 with slope 2, offset 1 -> values 1..21 -> inverted 20..0
            stored = int16(reshape(0:10, 1, 1, 11));
            in = fullfile(tc.Dir, 'ute_in.nii');
            niftiwrite(stored, in);
            info = niftiinfo(in);
            info.MultiplicativeScaling = 2; info.AdditiveOffset = 1;
            niftiwrite(stored, in, info);
            out = fullfile(tc.Dir, 'ute_inv.nii.gz');
            pct_ute_invert(in, out);
            v = double(niftiread(out));
            tc.verifyEqual(v(:)', 20:-2:0, 'AbsTol', 1e-6);
            tc.verifyEqual(niftiinfo(out).MultiplicativeScaling, 1);
        end

        function test_signature_unchanged_at_defaults(tc)
            % Explicit UTE defaults and absent keys record no UTE fields
            % (the always-recorded skull keys: test_pct_skull_definition)
            p = struct('pct', struct('skull_mapping', 'kosciessa'));
            [sig0, ~, ute] = pct_signature(p);
            p.pct.ute_invert = 0; p.pct.ute_normalisation = 'soft_tissue_peak';
            p.pct.ute_normalisation_percentile = 95; p.pct.ute_peak_distance = 50;
            sig1 = pct_signature(p);
            tc.verifyEqual(sig1, sig0);
            skull_keys = {'air_touching_bone', 'bone_floor', 'smoothing_sigma_mm'};
            tc.verifyEqual(sort(setdiff(fieldnames(rmfield_if(sig0, 'segmentation')), skull_keys))', {'signature_version', 'skull_mapping'});
            tc.verifyEqual(ute, struct('invert', 0, 'normalisation', 'soft_tissue_peak', 'percentile', 95, 'peak_distance', 50));
        end

        function test_signature_records_non_defaults(tc)
            p = struct('pct', struct('skull_mapping', 'miscouridou', 'ute_invert', 1, ...
                'ute_normalisation', 'brain_percentile', 'ute_normalisation_percentile', 90, 'ute_peak_distance', 30));
            sig = pct_signature(p);
            tc.verifyEqual(sig.ute_invert, 1);
            tc.verifyEqual(sig.ute_normalisation, 'brain_percentile');
            tc.verifyEqual(sig.ute_normalisation_percentile, 90);
            tc.verifyFalse(isfield(sig, 'ute_peak_distance'), 'Only the chosen rule''s setting is recorded');
            p.pct.ute_normalisation = 'image_histogram_peaks';
            sig = pct_signature(p);
            tc.verifyEqual(sig.ute_peak_distance, 30);
            tc.verifyFalse(isfield(sig, 'ute_normalisation_percentile'));
        end

        function test_signature_rejects_bad_settings(tc)
            p = struct('pct', struct('skull_mapping', 'kosciessa', 'ute_normalisation', 'median'));
            tc.verifyError(@() pct_signature(p), 'prestus:pct:unknownNormalisation');
            p = struct('pct', struct('skull_mapping', 'kosciessa', 'ute_normalisation_percentile', 120));
            tc.verifyError(@() pct_signature(p), 'prestus:pct:badPercentile');
            p = struct('pct', struct('skull_mapping', 'kosciessa', 'ute_peak_distance', 0));
            tc.verifyError(@() pct_signature(p), 'prestus:pct:badPeakDistance');
        end
    end
end

function [m2m, pct] = write_case(tc, ute, labels)
    % Lay the samples out as a 3D volume (one row), as the pipeline's images
    sz = [1 numel(ute) 1];
    m2m = fullfile(tc.Dir, 'm2m_sub-001');
    pct = fullfile(tc.Dir, 'pct');
    if ~isfolder(m2m); mkdir(m2m); end
    if ~isfolder(pct); mkdir(pct); end
    niftiwrite(single(reshape(ute, sz)), fullfile(pct, 'UTE_reg_thr0_corr.nii'), 'Compressed', true);
    niftiwrite(int16(reshape(labels, sz)), fullfile(m2m, 'final_tissues.nii'), 'Compressed', true);
end

function value = run_rule(m2m, pct, method, varargin)
    evalc('value = pct_ute_normalisation(m2m, pct, method, ''UTE_reg_thr0_corr.nii.gz'', varargin{:});');
    close all
end

function s = rmfield_if(s, f)
    if isfield(s, f)
        s = rmfield(s, f);
    end
end
