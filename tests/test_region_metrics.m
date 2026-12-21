classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_region_metrics < matlab.unittest.TestCase
% TEST_REGION_METRICS  Unit tests for the near-maximum, tissue summary, and region metrics (issue #67).
%
%   region_stats            near-maximum over a volume, small and empty regions
%   tissue_summary_columns  every quantity x tissue column, offsets, 2-D grids
%   region_metrics          target ROI, off-target brain (dilated margin),
%                           control ROI, Dice and contrasts on synthetic MNI
%                           NIfTIs with known values, through targeting_analysis
%
%   Run with:  results = runtests('tests/test_region_metrics.m');

    properties
        tmp
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.tmp = fullfile(tempdir, 'prestus_region_metrics_unittest');
            if exist(tc.tmp, 'dir'); rmdir(tc.tmp, 's'); end
            mkdir(tc.tmp);
            ws = warning('off', 'prestus:toolboxDefault');
            ws(2) = warning('off', 'prestus:noSimNIBS');
            tc.addTeardown(@() warning(ws));
        end
    end

    methods (TestMethodTeardown)
        function teardown(tc)
            if exist(tc.tmp, 'dir'); rmdir(tc.tmp, 's'); end
        end
    end

    methods (Test)
        % ── region_stats ────────────────────────────────────────────────
        function test_near_max_volume(tc)
            % 0.5 mm voxels: 1 mm³ = 8 voxels -> the 8th highest value
            v = [100, 90, 80, 70, 60, 50, 40, 30, 20, 10];
            s = region_stats(v, 0.125, 1);
            tc.verifyEqual(s.nearmax, 30);
            tc.verifyEqual(s.max, 100);
            tc.verifyEqual(s.mean, 55);
            tc.verifyEqual(s.volume_mm3, 1.25, 'AbsTol', 1e-12);
            % a single hot voxel does not set the near-maximum
            s = region_stats([1e6, ones(1, 20)], 0.125, 1);
            tc.verifyEqual(s.nearmax, 1);
            % 1 mm voxels: near-maximum of 1 mm³ is the maximum
            tc.verifyEqual(region_stats(v, 1, 1).nearmax, 100);
            % 0.75 mm voxels: at least 1 mm³ -> ceil(2.37) = 3 voxels
            tc.verifyEqual(region_stats(v, 0.75^3, 1).nearmax, 80);
            % non-finite values are ignored
            tc.verifyEqual(region_stats([NaN, 5, Inf, 3], 1, 1).max, 5);
        end

        function test_near_max_small_and_empty_region(tc)
            s = region_stats([5 4 3], 0.125, 1);        % 0.375 mm³ < 1 mm³
            tc.verifyTrue(isnan(s.nearmax));
            tc.verifyEqual(s.max, 5);
            s = region_stats([], 1, 1);
            tc.verifyTrue(isnan(s.mean) && isnan(s.max) && isnan(s.nearmax));
            tc.verifyEqual(s.volume_mm3, 0);
        end

        % ── tissue_summary_columns ──────────────────────────────────────
        function test_tissue_summary_all_columns(tc)
            p = struct('grid', struct('resolution_mm', 1, 'dims', [10 10 10]), ...
                'analysis', struct('near_max_mm3', 2));
            mask = struct('brain', false(10, 10, 10), 'skull', false(10, 10, 10), 'skin', false(10, 10, 10));
            mask.brain(2:5, 2:5, 2:5) = true;  mask.skull(7:8, :, :) = true;  mask.skin(10, :, :) = true;
            map = zeros(10, 10, 10);
            map(mask.brain) = 1;  map(3, 3, 3) = 50;   % one hot brain voxel
            map(mask.skull) = 2;  map(mask.skin) = 3;
            maps = struct('Ipa', map, 'P', 10 * map, 'MI', map / 10);
            r = tissue_summary_columns(struct(), maps, mask, p);
            for q = {'Ipa', 'P', 'MI'}
                for t = {'brain', 'skull', 'skin'}
                    tc.verifyTrue(isfield(r, sprintf('%s_nearmax_%s', q{1}, t{1})));
                    tc.verifyTrue(isfield(r, sprintf('%s_mean_%s', q{1}, t{1})));
                end
                tc.verifyTrue(isfield(r, sprintf('%s_mean_global', q{1})));
            end
            tc.verifyEqual(r.Ipa_nearmax_brain, 1, '2 mm³ near-max skips the single hot voxel');
            tc.verifyEqual(r.Ipa_mean_brain, (63 + 50) / 64, 'AbsTol', 1e-12);
            tc.verifyEqual(r.P_nearmax_skull, 20);
            tc.verifyEqual(r.MI_mean_skin, 0.3, 'AbsTol', 1e-12);
            tc.verifyEqual(r.Ipa_mean_global, mean(map(:)), 'AbsTol', 1e-12);

            % Offset per tissue (temperature rise above the tissue baseline)
            r = tissue_summary_columns(struct(), struct('riseT', map + 37), mask, p, ...
                'Offset', struct('brain', 37, 'skull', 37, 'skin', 36), 'Global', false);
            tc.verifyEqual(r.riseT_nearmax_skin, 4);
            tc.verifyFalse(isfield(r, 'riseT_mean_global'));

            % Works on a one-row table (thermal_analysis appends to the CSV table)
            T = tissue_summary_columns(table(1, 'VariableNames', {'subject_id'}), maps, mask, p);
            tc.verifyEqual(T.P_nearmax_skull, 20);
        end

        function test_tissue_summary_2d_grid_is_nan(tc)
            % Negative control: a 2-D pixel is no volume
            p = struct('grid', struct('resolution_mm', 1, 'dims', [10 10]));
            mask = struct('brain', true(10, 10), 'skull', false(10, 10), 'skin', false(10, 10));
            r = tissue_summary_columns(struct(), struct('P', ones(10, 10)), mask, p);
            tc.verifyTrue(isnan(r.P_nearmax_brain) && isnan(r.P_mean_brain) && isnan(r.P_mean_global));
        end

        % ── region_metrics (through targeting_analysis) ─────────────────
        function test_region_metrics_known_values(tc)
            [p, sub_dir] = synthetic_run(tc.tmp, true, true);
            t = targeting_analysis(p, 'Write', false);

            % every region x quantity x stat column exists
            for r = {'roi', 'offtgt', 'ctrl'}
                for q = {'I', 'P', 'MI', 'riseT', 'CEM43'}
                    for s = {'mean', 'max', 'nearmax'}
                        tc.verifyTrue(ismember(sprintf('%s_%s_%s', r{1}, q{1}, s{1}), ...
                            t.Properties.VariableNames));
                    end
                end
            end
            % target ROI: P = 1000 throughout
            tc.verifyEqual(t.roi_P_mean, 1000);
            tc.verifyEqual(t.roi_I_mean, 10, 'AbsTol', 1e-5);
            tc.verifyEqual(t.roi_riseT_mean, 1, 'AbsTol', 1e-6);
            tc.verifyEqual(t.roi_I_mean, t.roi_mean_intensity, 'AbsTol', 1e-9);
            % Dice: ROI 125 voxels inside a 343-voxel focal volume
            tc.verifyEqual(t.roi_coverage, 1);
            tc.verifyEqual(t.roi_dice, 2 * 125 / (125 + 343), 'AbsTol', 1e-12);
            % off-target: the 3000 voxel 3 mm from the ROI is excluded by the
            % 5 mm margin; the single 5000 voxel 7 mm away is in, and sets the
            % max but not the 2 mm³ near-max
            tc.verifyEqual(t.offtgt_P_max, 5000);
            tc.verifyEqual(t.offtgt_P_nearmax, 100);
            brain_mm3 = 22^3;
            tc.verifyLessThan(t.offtgt_volume_mm3, brain_mm3 - 125);
            tc.verifyGreaterThan(t.offtgt_volume_mm3, brain_mm3 - 15^3);
            % control ROI (2 mm grid): P = 100, outside the focal volume
            tc.verifyEqual(t.ctrl_P_mean, 100);
            tc.verifyEqual(t.ctrl_coverage, 0);
            tc.verifyEqual(t.ctrl_volume_mm3, 32 * 8);
            % contrasts
            tc.verifyEqual(t.roi_vs_ctrl_P, 10, 'AbsTol', 1e-9);
            tc.verifyEqual(t.roi_vs_ctrl_riseT, 10, 'AbsTol', 1e-4);
            tc.verifyEqual(t.roi_vs_offtgt_P, 10, 'AbsTol', 1e-9);
            tc.verifyEqual(t.roi_vs_skin_P, 2, 'AbsTol', 1e-9);
            tc.verifyEqual(t.coverage_diff_ctrl, 1);
            tc.verifyTrue(isfolder(sub_dir));
        end

        function test_region_metrics_negative_controls(tc)
            % No ROIs: every region column exists and is NaN
            [p, ~] = synthetic_run(tc.tmp, false, true);
            t = targeting_analysis(p, 'Write', false);
            names = t.Properties.VariableNames(startsWith(t.Properties.VariableNames, ...
                {'offtgt_', 'ctrl_', 'roi_vs_'}));
            tc.verifyNotEmpty(names);
            for k = 1:numel(names)
                tc.verifyTrue(isnan(t.(names{k})), names{k});
            end
            tc.verifyTrue(isnan(t.roi_P_mean) && isnan(t.roi_dice));

            % No thermal maps: thermal columns NaN, acoustic ones set
            [p, ~] = synthetic_run(tc.tmp, true, false);
            t = targeting_analysis(p, 'Write', false);
            tc.verifyTrue(isnan(t.roi_riseT_mean) && isnan(t.roi_CEM43_max) && isnan(t.roi_vs_ctrl_riseT));
            tc.verifyEqual(t.roi_P_mean, 1000);

            % ROI outside the brain: the off-target brain is the whole brain
            [p, ~] = synthetic_run(tc.tmp, true, true);
            roi = false(30, 30, 30); roi(1:3, 1:3, 1:3) = true;
            write_nii(fullfile(tc.tmp, 'roi_out'), uint8(roi), mni_affine());
            p.analysis.target_roi_mni = fullfile(tc.tmp, 'roi_out.nii.gz');
            p.analysis.offtarget_margin_mm = 0.5;
            t = targeting_analysis(p, 'Write', false);
            tc.verifyEqual(t.offtgt_volume_mm3, 22^3);
        end
    end
end

% =========================================================================
function [p, sub_dir] = synthetic_run(root, with_rois, with_thermal)
% MNI grid 30³ at 1 mm. Brain (label 2) = voxels 5:26; target ROI 13:17;
% focal volume 12:18; P = 100 in the brain, 1000 in the ROI, 3000 at 3 mm
% and 5000 at 7 mm from the ROI (single voxels); I = P/100, MI = P/1000,
% riseT = P/1000, CEM43 = P/10000.
    sub_dir = fullfile(root, 'sim', 'sub-001');
    if exist(sub_dir, 'dir'); rmdir(sub_dir, 's'); end
    nii_dir = fullfile(sub_dir, 'nii'); mkdir(nii_dir);
    T = mni_affine();
    sz = [30 30 30];
    labels = ones(sz, 'uint8');                 % 1 = water
    labels(5:26, 5:26, 5:26) = 2;               % 2 = brain
    P = zeros(sz);
    P(labels == 2) = 100;
    P(13:17, 13:17, 13:17) = 1000;
    P(10, 15, 15) = 3000;                       % 3 mm from the ROI edge
    P(6, 15, 15)  = 5000;                       % 7 mm from the ROI edge
    focal = false(sz); focal(12:18, 12:18, 12:18) = true;
    stem = @(type) fullfile(nii_dir, ['sub-001_layered_MNI_' type]);
    write_nii(stem('medium_masks'), labels, T);
    write_nii(stem('focal_mask_3dB'), uint8(focal), T);
    write_nii(stem('pressure'), single(P), T);
    write_nii(stem('Ipa'), single(P / 100), T);
    write_nii(stem('MI'), single(P / 1000), T);
    if with_thermal
        write_nii(stem('heatrise'), single(P / 1000), T);
        write_nii(stem('CEM43'), single(P / 10000), T);
    end
    % metrics CSV with the skin near-maximum
    writetable(table(1, 500, 'VariableNames', {'subject_id', 'P_nearmax_skin'}), ...
        fullfile(sub_dir, 'sub-001_layered.csv'));

    analysis = struct('near_max_mm3', 2, 'offtarget_margin_mm', 5);
    if with_rois
        roi = false(sz); roi(13:17, 13:17, 13:17) = true;
        write_nii(fullfile(root, 'roi'), uint8(roi), T);
        % control ROI on a 2 mm grid: 2x4x4 voxels of 8 mm³ centred on the 1 mm
        % voxels x 20, 22 and y, z 6, 8, 10, 12 (world = voxel - 16 mm): in the
        % brain, outside the focal volume, P = 100
        Tc = eye(4) * 2; Tc(4, :) = [4 -10 -10 1];
        ctrl = false(10, 10, 10); ctrl(1:2, 1:4, 1:4) = true;
        write_nii(fullfile(root, 'ctrl'), uint8(ctrl), Tc);
        analysis.target_roi_mni  = fullfile(root, 'roi.nii.gz');
        analysis.control_roi_mni = fullfile(root, 'ctrl.nii.gz');
    end
    p = struct('subject_id', 1, 'simulation', struct('medium', 'layered'), ...
        'io', struct('output_affix', '', 'dir_output', sub_dir), ...
        'placement', struct('mode', 'manual'), 'analysis', analysis, ...
        'study', struct('condition', 'A'), ...
        'medium_properties', struct('water', struct(), 'brain', struct()));
end

function T = mni_affine()
% 1 mm, origin at voxel 0 = (-15, -15, -15) mm (row-vector convention)
    T = eye(4); T(4, 1:3) = [-15 -15 -15];
end

function write_nii(stem, vol, T)
    niftiwrite(vol, stem, 'Compressed', true);
    info = niftiinfo([stem '.nii.gz']);
    info.Transform = affine3d(T);
    info.TransformName = 'Sform';
    niftiwrite(vol, stem, info, 'Compressed', true);
end
