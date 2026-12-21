classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'water'}) test_source_stability_limit < matlab.unittest.TestCase
% TEST_SOURCE_STABILITY_LIMIT  SOURCE_SENSOR_SETUP applies the stability limit before the source is built.
%
%   The pipeline used to build the source, run checkStability, and rebuild
%   the source at dt = limit * grid.source_limit_fraction. With the option
%   StabilityMedium the check runs once, before the single build. Checks:
%   the adapted time step, Nt, and source equal those of the old two-call
%   retry; a stable step, grid.source_limit_fraction = 0, and an explicit
%   grid_time_step are left unchanged (negative controls, with the same
%   medium whose limit forces the adaptation). Small water grid.
%
%   Run with:   results = runtests('tests/test_source_stability_limit.m');

    methods (Test, TestTags = {'source'})

        function test_adapted_step_matches_the_old_retry(tc)
            p = tc.params('adapt');
            fast = tc.unstable_medium(p);           % finite limit below the automatic dt
            tp = p.transducer(1).trans_pos; fp = p.transducer(1).focus_pos;

            % old route: build, check, rebuild at the limited step
            kg0 = source_sensor_setup(p, 1500, tp, fp, [], 1500);
            limit = checkStability(kg0, fast);
            tc.assertGreaterThan(kg0.dt, limit, 'precondition: this medium must need a smaller step');
            [kg_old, src_old] = source_sensor_setup(p, 1500, tp, fp, ...
                limit * p.grid.source_limit_fraction, 1500);

            % new route: one call
            [kg_new, src_new] = source_sensor_setup(p, 1500, tp, fp, [], 1500, 'StabilityMedium', fast);

            tc.verifyEqual(kg_new.dt, kg_old.dt);
            tc.verifyEqual(kg_new.Nt, kg_old.Nt);
            tc.verifyEqual(src_new.p_mask, src_old.p_mask);
            tc.verifyEqual(src_new.p, src_old.p);
        end

        function test_stable_step_is_kept(tc)
            p = tc.params('stable');
            tp = p.transducer(1).trans_pos; fp = p.transducer(1).focus_pos;
            kg_plain = source_sensor_setup(p, 1500, tp, fp, [], 1500);
            kg = source_sensor_setup(p, 1500, tp, fp, [], 1500, 'StabilityMedium', tc.medium(p, 1500));
            tc.verifyEqual(kg.dt, kg_plain.dt);
        end

        function test_limit_fraction_zero_skips_the_check(tc)
            p = tc.params('off');
            p.grid.source_limit_fraction = 0;
            tp = p.transducer(1).trans_pos; fp = p.transducer(1).focus_pos;
            kg_plain = source_sensor_setup(p, 1500, tp, fp, [], 1500);
            kg = source_sensor_setup(p, 1500, tp, fp, [], 1500, 'StabilityMedium', tc.unstable_medium(p));
            tc.verifyEqual(kg.dt, kg_plain.dt);
        end

        function test_explicit_time_step_is_not_rechecked(tc)
            p = tc.params('explicit');
            tp = p.transducer(1).trans_pos; fp = p.transducer(1).focus_pos;
            kg_plain = source_sensor_setup(p, 1500, tp, fp, [], 1500);
            dt = kg_plain.dt;                       % above the unstable medium's limit
            kg = source_sensor_setup(p, 1500, tp, fp, dt, 1500, 'StabilityMedium', tc.unstable_medium(p));
            tc.verifyEqual(kg.dt, dt);
        end

        function test_saved_source_is_never_loaded(tc)
            % A kwave_source.mat already on disk is an output, not a cache: with
            % io.overwrite_files 'never' the source is still built fresh
            p = tc.params('nocache');
            tp = p.transducer(1).trans_pos; fp = p.transducer(1).focus_pos;
            [~, fresh] = source_sensor_setup(p, 1500, tp, fp, [], 1500);
            p.io.overwrite_files = 'never';
            p.io.save_source_matrices = 1;
            [~, ~, ~, ~] = source_sensor_setup(p, 1500, tp, fp, [], 1500);   % writes the file
            f = dir(fullfile(p.io.dir_cache, '*kwave_source*.mat'));
            tc.assertNotEmpty(f, 'precondition: the source file was saved');
            source = struct('p_mask', [], 'p', 0); source_labels = 0; %#ok<NASGU>
            save(fullfile(f(1).folder, f(1).name), 'source', 'source_labels', '-v7.3');   % planted
            [~, src] = source_sensor_setup(p, 1500, tp, fp, [], 1500);
            tc.verifyEqual(src.p, fresh.p);
            tc.verifyEqual(src.p_mask, fresh.p_mask);
        end

    end

    methods (Access = private)

        function p = params(~, tag)
            d = fullfile(tempdir, ['prestus_test_stability_limit_', tag]);
            p = make_minimal_parameters(d);
            p.grid.dims = p.grid.default_dims;
            p.grid.source_limit_fraction = 0.9;
            p.io.dir_cache = d;
            if ~isfolder(d), mkdir(d); end
            p.io.overwrite_files = 'always';
            p.io.save_source_matrices = 0;
        end

        function m = medium(~, p, c)
            % homogeneous and lossless: k-space is unconditionally stable (limit Inf)
            m = struct('sound_speed', c * ones(p.grid.dims, 'single'), ...
                'density', 1000 * ones(p.grid.dims, 'single'));
        end

        function m = unstable_medium(tc, p)
            % water with an 8000 m/s block and the minimum as reference speed:
            % a finite limit (checkStability) below the dt set for 1500 m/s
            m = tc.medium(p, 1500);
            d = p.grid.dims;
            m.sound_speed(1:ceil(d(1)/4), :, :) = 8000;
            m.sound_speed_ref = 'min';
        end

    end
end
