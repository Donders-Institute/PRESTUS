classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_tic_itrusst < matlab.unittest.TestCase
% TEST_TIC_ITRUSST  Cranial thermal index with the ITRUSST inputs and levels.
%
% ITRUSST (Aubry et al., 2025, section 2.2.2, Table 1): D_eq is the beam
% diameter on the outer skull surface, W0 is averaged over the exposure with
% a window of at most 30 s, and each TI band allows a maximum exposure time.
% Checked: every Table 1 band in both directions (TIC_NSR_LEVELS); the
% averaging window for trains shorter and longer than 30 s, for short
% exposures, and for repeating trains without ptrd (COMPUTE_TIC); D_eq from the rim-to-focus cone on a synthetic
% skull slab (TIC_BEAM_DIAMETER_MM); the TIC limit read from the metrics
% table (GET_RISK_LIMITS). Negative controls: the whole-period duty of the
% earlier code, a beam axis without skull, a skull beyond the focus, and
% D_eq leaving the modelled power unchanged.
%
%   results = runtests('tests/test_tic_itrusst.m');

    properties (TestParameter)
        band = struct( ...
            'b1', struct('ti', 1.8, 't', 80*60), ...
            'b2', struct('ti', 2.3, 't', 40*60), ...
            'b3', struct('ti', 2.9, 't', 10*60), ...
            'b4', struct('ti', 3.5, 't', 160), ...
            'b5', struct('ti', 4.5, 't', 40), ...
            'b6', struct('ti', 5.5, 't', 10));
        exposure = struct( ...
            'e10s',  struct('s', 10,      'ti', 6.0), ...
            'e40s',  struct('s', 40,      'ti', 5.0), ...
            'e160s', struct('s', 160,     'ti', 4.0), ...
            'e10m',  struct('s', 600,     'ti', 3.0), ...
            'e40m',  struct('s', 2400,    'ti', 2.5), ...
            'e80m',  struct('s', 4800,    'ti', 2.0), ...
            'e2h',   struct('s', 7200,    'ti', 1.5), ...
            'e11s',  struct('s', 11,      'ti', 5.0));
    end

    methods (Test)

        %% Table 1 levels
        function test_band_max_exposure(tc, band)
            [~, t] = tic_nsr_levels(NaN, band.ti);
            tc.verifyEqual(t, band.t);
        end

        function test_band_edges_inclusive(tc)
            edges = [2.0 2.5 3.0 4.0 5.0 6.0];
            times = [80*60 40*60 10*60 160 40 10];
            for i = 1:numel(edges)
                [~, t] = tic_nsr_levels(NaN, edges(i));
                tc.verifyEqual(t, times(i), sprintf('TI = %.1f', edges(i)));
            end
        end

        function test_low_and_excess_ti(tc)
            [~, t] = tic_nsr_levels(NaN, 1.5);
            tc.verifyEqual(t, Inf);
            [~, t] = tic_nsr_levels(NaN, 6.01);
            tc.verifyEqual(t, 0);
            [~, t] = tic_nsr_levels(NaN, NaN);
            tc.verifyTrue(isnan(t));
        end

        function test_limit_for_exposure(tc, exposure)
            tc.verifyEqual(tic_nsr_levels(exposure.s), exposure.ti);
        end

        function test_unknown_exposure_is_informational(tc)
            tc.verifyEqual(tic_nsr_levels(NaN), Inf);
            tc.verifyEqual(tic_nsr_levels(0), Inf);
        end

        %% averaging window (compute_tic)
        function test_train_longer_than_window(tc)
            % 10 s trains every 60 s for 10 min: 30 s window holds one train
            [~, info] = compute_tic(local_params(0.1, 1, 10, 60, 600), local_tr(), 30);
            tc.verifyEqual(info.window_s, 30);
            tc.verifyEqual(info.duty_cycle, 0.1 * 10/30, 'AbsTol', 1e-12);
            tc.verifyNotEqual(info.duty_cycle, 0.1 * 10/60);   % negative control: whole-period duty
        end

        function test_train_shorter_than_window(tc)
            % 5 s trains every 10 s: three full periods in 30 s
            [~, info] = compute_tic(local_params(0.1, 1, 5, 10, 600), local_tr(), 30);
            tc.verifyEqual(info.duty_cycle, 0.1 * 0.5, 'AbsTol', 1e-12);
        end

        function test_exposure_shorter_than_window(tc)
            % one 10 s train: the window is the 10 s exposure
            [~, info] = compute_tic(local_params(0.06, 0.2, 10, 60, 10), local_tr(), 30);
            tc.verifyEqual(info.window_s, 10);
            tc.verifyEqual(info.exposure_s, 10);
            tc.verifyEqual(info.duty_cycle, 0.3, 'AbsTol', 1e-12);
        end

        function test_repeating_trains_without_ptrd(tc)
            % trains repeat (ptri > ptd) but ptrd is unset: exposure unknown, 30 s window
            [~, info] = compute_tic(local_params(0.1, 1, 20, 40, 0), local_tr(), 30);
            tc.verifyTrue(isnan(info.exposure_s));
            tc.verifyEqual(info.window_s, 30);
            tc.verifyEqual(info.duty_cycle, 0.1 * 20/30, 'AbsTol', 1e-12);
        end

        function test_exposure_from_single_train(tc)
            p = local_params(0.1, 1, 20, 0, 0);
            [~, info] = compute_tic(p, local_tr(), 30);
            tc.verifyEqual(info.exposure_s, 20);
            tc.verifyEqual(info.duty_cycle, 0.1, 'AbsTol', 1e-12);
        end

        %% D_eq
        function test_deq_scales_tic_not_power(tc)
            p = local_params(0.1, 1, 10, 10, 60);
            [tic_ap, info_ap] = compute_tic(p, local_tr(), 30);
            [tic_sk, info_sk] = compute_tic(p, local_tr(), 30, 1, 'Deq_mm', 32);
            tc.verifyEqual(info_ap.Deq_cm, 6.4);
            tc.verifyEqual(info_sk.Deq_cm, 3.2);
            tc.verifyEqual(info_sk.W0_mW, info_ap.W0_mW, 'RelTol', 1e-12);   % emitting area stays the aperture
            tc.verifyEqual(tic_sk / tic_ap, 2, 'RelTol', 1e-12);
            tc.verifyEqual(info_sk.Deq_source, 'beam at outer skull surface');
        end

        function test_deq_nan_falls_back_to_aperture(tc)
            [~, info] = compute_tic(local_params(0.1, 1, 10, 10, 60), local_tr(), 30, 1, 'Deq_mm', NaN);
            tc.verifyEqual(info.Deq_cm, 6.4);
            tc.verifyEqual(info.Deq_source, 'transducer aperture');
        end

        function test_beam_cone_at_skull_slab(tc)
            % apex at z = 1, focus at z = 1 + 85 mm (1 mm voxels), skull slab from z = 31
            res = 1; tr = local_tr();
            [skull, apex, focus] = local_slab_grid(31, 36, 85);
            deq = tic_beam_diameter_mm(tr, apex, focus, skull, res);
            D = 64; R = 85;
            h = 85 - (R - sqrt(R^2 - (D/2)^2));
            L = 85 - 30;                              % skull entry 30 mm from the apex
            tc.verifyEqual(deq, D * L / h, 'RelTol', 0.02);
            tc.verifyLessThan(deq, D);
        end

        function test_no_skull_on_axis(tc)
            [skull, apex, focus] = local_slab_grid(31, 36, 85);
            skull(:) = false;
            tc.verifyTrue(isnan(tic_beam_diameter_mm(local_tr(), apex, focus, skull, 1)));
            tc.verifyTrue(isnan(tic_beam_diameter_mm(local_tr(), apex, focus, [], 1)));
        end

        function test_skull_beyond_focus_ignored(tc)
            [skull, apex, focus] = local_slab_grid(95, 100, 85);
            tc.verifyTrue(isnan(tic_beam_diameter_mm(local_tr(), apex, focus, skull, 1)));
        end

        %% limits
        function test_risk_limit_from_metrics(tc)
            for layered = [true false]
                tc.verifyEqual(get_risk_limits(layered).TIC.limit, Inf);
                m = table(1.2, 4.0, 'VariableNames', {'TIC', 'TIC_limit'});
                tc.verifyEqual(get_risk_limits(layered, m).TIC.limit, 4.0);
                m.TIC_limit = Inf;
                tc.verifyEqual(get_risk_limits(layered, m).TIC.limit, Inf);
            end
        end

    end
end

function p = local_params(pd, pri, ptd, ptri, ptrd)
    p = struct();
    p.timing = struct('pd', pd, 'pri', pri, 'ptd', ptd, 'ptri', ptri, 'ptrd', ptrd);
    p.medium_properties.water = struct('density', 994, 'sound_speed', 1500);
end

function tr = local_tr()
    tr = struct('type', 'annular');
    tr.annular = struct('elem_od_mm', [32 64], 'elem_id_mm', [0 33], ...
                        'elem_p_amp', [50e3 50e3], 'curv_radius_mm', 85);
end

function [skull, apex, focus] = local_slab_grid(z0, z1, f_mm)
    n = [41 41 f_mm + 20];
    skull = false(n);
    skull(:, :, z0:z1) = true;
    apex  = [21 21 1];
    focus = [21 21 1 + f_mm];
end
