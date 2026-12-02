classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_freefield_levels < matlab.unittest.TestCase
% TEST_FREEFIELD_LEVELS  Free-water ISPPA columns of the results CSV.
%
% freefield_isppa_wcm2 is the level of the reported field and
% freefield_isppa_drive_wcm2 the level at the simulated drive, for every way a
% run reaches its reported level: k-Wave/jwave rescaled by APPLY_ISPPA_SCALING,
% not rescaled, BabelBrain rescaled in its wrapper, and no baseline; and
% freefield_source for each origin, including the analytical prediction.
% Pure logic: no k-Wave, no data.
%
%   results = runtests('tests/test_freefield_levels.m');

    methods (Test)
        function rescaled_kwave_reports_the_target(tc)
            % drive 49.46 W/cm^2 rescaled to 29.94 (k-Plan emulation case)
            prov = struct('freefield_isppa_wcm2', 49.46);
            sd = struct('isppa_scale_p', sqrt(29.94 / 49.46));
            [scaled, drive] = freefield_levels(prov, sd);
            tc.verifyEqual(scaled, 29.94, 'AbsTol', 1e-10);
            tc.verifyEqual(drive, 49.46);
        end

        function scaling_via_apply_isppa_scaling(tc)
            % end to end with the scaling function itself
            p = struct('modules', struct('run_water_baseline', 'auto'), ...
                'transducer', struct('target_isppa_wcm2', 30));
            prov = struct('freefield_isppa_wcm2', 12, 'freefield_source', 'kwave_simulation');
            sd = struct('p_max_all', ones(2, 2, 2));
            sd = apply_isppa_scaling(sd, prov, p);
            [scaled, drive] = freefield_levels(prov, sd);
            tc.verifyEqual(scaled, 30, 'RelTol', 1e-10);
            tc.verifyEqual(drive, 12);
        end

        function unscaled_run_reports_equal_levels(tc)
            [scaled, drive] = freefield_levels(struct('freefield_isppa_wcm2', 30.21), struct());
            tc.verifyEqual(scaled, 30.21);
            tc.verifyEqual(drive, 30.21);
        end

        function babelbrain_takes_drive_from_amp_calibration(tc)
            prov = struct('freefield_isppa_wcm2', 30);   % the wrapper set it to the target
            sd = struct('amp_calibration', struct('achieved_freewater_isppa_wcm2', 9.99, ...
                'target_isppa_wcm2', 30), 'isppa_scale_p', 2);   % isppa_scale_p must not rescale again
            [scaled, drive] = freefield_levels(prov, sd);
            tc.verifyEqual(scaled, 30);
            tc.verifyEqual(drive, 9.99);
        end

        function no_baseline_gives_nan(tc)
            for prov = {struct(), struct('freefield_isppa_wcm2', NaN), struct('freefield_isppa_wcm2', [])}
                [scaled, drive] = freefield_levels(prov{1}, struct('isppa_scale_p', 2));
                tc.verifyTrue(isnan(scaled) && isnan(drive));
            end
        end

        function source_names_every_origin(tc)
            % freefield_source for each way the reference is reached
            sd = struct();
            cases = { ...
                struct('freefield_isppa_wcm2', 12, 'freefield_source', 'kwave_simulation'), 'kwave_simulation'; ...
                struct('freefield_isppa_wcm2', 12, 'freefield_source', 'jwave_water_sim'),  'jwave_water_sim'; ...
                struct('freefield_isppa_wcm2', 12, 'freefield_source', 'acoustic_input'),   'acoustic_input'; ...
                struct('freefield_isppa_wcm2', 12), 'kwave_simulation'; ...   % unrecorded: only a simulation writes it
                lib_prov(true),  'library_kwave'; ...
                lib_prov(false), 'library_analytical'; ...
                struct('tx_calibration', struct('isppa_wcm2', 30, 'isppa_source', 'library')), 'library'};
            for k = 1:size(cases, 1)
                [scaled, drive, src] = freefield_levels(cases{k, 1}, sd);
                tc.verifyEqual(src, cases{k, 2}, sprintf('case %d', k));
                tc.verifyTrue(isfinite(scaled) && scaled == drive, sprintf('case %d', k));
            end
        end

        function library_value_without_target_is_reported(tc)
            % a library drive with no target: no baseline runs, the library
            % ISPPA is the reference (was NaN before the source was tracked)
            [scaled, drive, src] = freefield_levels(lib_prov(true), struct());
            tc.verifyEqual([scaled, drive], [30 30]);
            tc.verifyEqual(src, 'library_kwave');
        end

        function library_matching_target_keeps_library_source(tc)
            % ACOUSTIC_WATER_BASELINE copies the calibration value without a source
            prov = lib_prov(false);
            prov.freefield_isppa_wcm2 = 30;
            [~, ~, src] = freefield_levels(prov, struct());
            tc.verifyEqual(src, 'library_analytical');
        end

        function prediction_fills_in_without_a_reference(tc)
            pred = struct('isppa_wcm2', 41.5, 'method', 'rayleigh_annular');
            [scaled, drive, src] = freefield_levels(struct(), struct(), pred);
            tc.verifyEqual([scaled, drive], [41.5 41.5]);
            tc.verifyEqual(src, 'rayleigh_annular');
        end

        function prediction_never_replaces_a_reference(tc)
            % negative control: a simulated baseline wins over the prediction
            prov = struct('freefield_isppa_wcm2', 12, 'freefield_source', 'kwave_simulation');
            pred = struct('isppa_wcm2', 41.5, 'method', 'rayleigh_annular');
            [scaled, drive, src] = freefield_levels(prov, struct(), pred);
            tc.verifyEqual([scaled, drive], [12 12]);
            tc.verifyEqual(src, 'kwave_simulation');
        end

        function nothing_available_is_none(tc)
            pred = struct('isppa_wcm2', NaN, 'method', 'none');
            [scaled, drive, src] = freefield_levels(struct(), struct(), pred);
            tc.verifyTrue(isnan(scaled) && isnan(drive));
            tc.verifyEqual(src, 'none');
        end

        function babelbrain_source_without_record(tc)
            prov = struct('freefield_isppa_wcm2', 30);
            sd = struct('amp_calibration', struct('achieved_freewater_isppa_wcm2', 9.99));
            [~, ~, src] = freefield_levels(prov, sd);
            tc.verifyEqual(src, 'babelbrain_water_sim');
        end

        function negative_control_scale_factor_matters(tc)
            % the reported level must follow the applied factor, not the drive
            prov = struct('freefield_isppa_wcm2', 49.46);
            scaled = freefield_levels(prov, struct('isppa_scale_p', 0.5));
            tc.verifyNotEqual(scaled, 49.46);
            tc.verifyEqual(scaled, 49.46 * 0.25, 'AbsTol', 1e-10);
        end
    end
end

function prov = lib_prov(kwave_calibrated)
% Provenance of a library transducer (LOAD_TRANSDUCER_FROM_LIBRARY)
    prov = struct('tx_calibration', struct('isppa_wcm2', 30, 'isppa_source', 'library', ...
        'amp_kwave_calibrated', kwave_calibrated));
end
