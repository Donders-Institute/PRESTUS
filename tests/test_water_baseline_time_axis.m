classdef (SharedTestFixtures = {prestus_paths}) test_water_baseline_time_axis < matlab.unittest.TestCase
% TEST_WATER_BASELINE_TIME_AXIS  Free-water baseline on a time axis sized to its own grid
%
% Unit (no k-Wave run): CWSourceMatrix.with_nt keeps the first Nt columns and
% rejects Nt out of range; WATER_BASELINE_TIME_AXIS with grid.water_baseline_time
% 'beam' shortens the time axis by the rule ramp + transits x diagonal / c +
% window, keeps the window length, cuts dense and lazy sources alike, and
% leaves the head run's kWaveGrid (a handle) unchanged. 'beam' is the default;
% 'full', sim_time_us, axisymmetric grids and a missing window keep the head
% run's time axis.
%
% Physics (2D k-Wave, MATLAB CPU, a few minutes): a focused arc in water on a
% grid much wider than the beam, as in TEST_WATER_BASELINE_BOX. The free-water
% ISPPA with 'beam' matches 'full' (dense and lazy source); negative control: a
% run with 0.25 transits, too short to reach the focus in steady state, does not.
%
%   Run with:   results = runtests('tests/test_water_baseline_time_axis.m');

    properties
        P; Kgrid; Source; Sensor
    end

    methods (TestMethodSetup)
        function setup_case(tc)
            res = 0.5; dx = res * 1e-3; f = 500e3; c = 1500;
            Nx = 288; Ny = 448;                         % beam along x, wide in y
            kgrid = kWaveGrid(Nx, dx, Ny, dx);
            kgrid.makeTime(c, 0.3, 2 * Nx * dx / c);
            R = 128;                                    % 64 mm curvature radius [voxels]
            apex  = [12, Ny / 2];
            focus = [12 + R, Ny / 2];
            arc = makeArc([Nx, Ny], apex, R, 2 * 60 + 1, focus);
            source = struct('p_mask', arc);
            n = nnz(arc);
            source.p = createCWSignals(kgrid.t_array, f, 1e5 * ones(n, 1), zeros(n, 1));
            window = round(3 / f / kgrid.dt);           % last 3 periods, as SOURCE_SENSOR_SETUP
            sensor = struct('mask', true(Nx, Ny), 'record', {{'p_max_all'}}, ...
                'record_start_index', kgrid.Nt - window + 1);

            p = struct();
            p.grid = struct('resolution_mm', res, 'pml_size', 20, 'axisymmetric', 0, 'dims', [Nx, Ny], ...
                'water_baseline_grid', 'beam');
            p.simulation = struct('code_type', 'matlab_cpu', 'precision', 'single', 'interactive', 0, ...
                'debug', 0, 'medium', 'water');
            p.io = struct('output_affix', '_wbtime', 'dir_cache', tempdir);
            p.medium_properties.water = struct('sound_speed', c, 'density', 1000, 'alpha_coeff', 0, 'alpha_power', 1.43);
            p.transducer = struct('type', 'annular', 'trans_pos', apex, 'focus_pos', focus, 'freq_hz', f, ...
                'annular', struct('curv_radius_mm', R * res, 'elem_p_amp', 1e5));
            tc.P = p; tc.Kgrid = kgrid; tc.Source = source; tc.Sensor = sensor;
        end
    end

    methods (Test, TestTags = {'unit', 'water_baseline'})

        function test_with_nt_keeps_first_columns(tc)
            M = CWSourceMatrix([1; 2; 3], [0.5; -1; 0], 2 * pi * 5e5, 1e-8, 50);
            S = with_nt(M, 20);
            tc.verifyEqual(size(S), [3, 20]);
            full_M = full(M);
            tc.verifyEqual(full(S), full_M(:, 1:20));
            tc.verifyEqual(S(:, 7), M(:, 7));
            tc.verifyEqual(size(with_nt(M, 50)), [3, 50]);
        end

        function test_with_nt_rejects_out_of_range(tc)
            M = CWSourceMatrix([1; 2], [0; 1], 2 * pi * 5e5, 1e-8, 50);
            tc.verifyError(@() with_nt(M, 0),   'CWSourceMatrix:withNt');
            tc.verifyError(@() with_nt(M, 51),  'CWSourceMatrix:withNt');
            tc.verifyError(@() with_nt(M, 2.5), 'CWSourceMatrix:withNt');
        end

        function test_beam_is_default(tc)
            [k0, s0, sn0] = water_baseline_box(tc.P, tc.Kgrid, tc.Source, tc.Sensor);
            [kb, ~, ~, info] = water_baseline_time_axis(tc.P, k0, s0, sn0, 1500);   % key not set
            tc.verifyEqual(info.mode, 'beam');
            tc.verifyLessThan(kb.Nt, k0.Nt);
        end

        function test_full_keeps_time_axis(tc)
            p = tc.P; p.grid.water_baseline_time = 'full';
            [kb, sb, snb, info] = water_baseline_time_axis(p, tc.Kgrid, tc.Source, tc.Sensor, 1500);
            tc.verifyEqual(info.mode, 'full');
            tc.verifySameHandle(kb, tc.Kgrid);
            tc.verifyEqual(sb.p, tc.Source.p);
            tc.verifyEqual(snb.record_start_index, tc.Sensor.record_start_index);
        end

        function test_beam_follows_the_rule(tc)
            p = tc.P; p.grid.water_baseline_time = 'beam';
            [k0, s0, sn0] = water_baseline_box(p, tc.Kgrid, tc.Source, tc.Sensor);   % beam box
            nt_head = k0.Nt;
            window = nt_head - sn0.record_start_index + 1;
            [kb, sb, snb, info] = water_baseline_time_axis(p, k0, s0, sn0, 1500);

            diagonal = norm([k0.Nx, k0.Ny] * k0.dx);
            t_end = 4 / 5e5 + diagonal / 1500 + window * k0.dt;
            nt = min(nt_head, ceil(t_end / k0.dt));
            tc.assertLessThan(nt, nt_head, 'The test case must shorten the run.');
            tc.verifyEqual(info.nt, nt);
            tc.verifyEqual([kb.Nx, kb.Ny, kb.Nt], [k0.Nx, k0.Ny, nt]);
            tc.verifyEqual(kb.dt, k0.dt);
            tc.verifyEqual(sb.p, s0.p(:, 1:nt));
            tc.verifyEqual(sb.p_mask, s0.p_mask);
            tc.verifyEqual(nt - snb.record_start_index + 1, window);   % window keeps its length
            tc.verifyEqual(k0.Nt, nt_head);                            % input grid unchanged
        end

        function test_head_grid_handle_unchanged(tc)
            % No box crop (grid.water_baseline_grid 'full'): the baseline grid is the
            % head run's kWaveGrid handle; shortening must not change that run's time axis
            p = tc.P; p.grid.water_baseline_time = 'beam';
            kgrid = kWaveGrid(tc.Kgrid.Nx, tc.Kgrid.dx, tc.Kgrid.Ny, tc.Kgrid.dy);
            kgrid.setTime(2 * tc.Kgrid.Nt, tc.Kgrid.dt);              % long head run
            n = nnz(tc.Source.p_mask);
            src = tc.Source;
            src.p = CWSourceMatrix(1e5 * ones(n, 1), zeros(n, 1), 2 * pi * 5e5, kgrid.dt, kgrid.Nt);
            sensor = tc.Sensor;
            sensor.record_start_index = kgrid.Nt - (tc.Kgrid.Nt - tc.Sensor.record_start_index);
            [kb, sb, ~, info] = water_baseline_time_axis(p, kgrid, src, sensor, 1500);
            tc.assertLessThan(info.nt, kgrid.Nt, 'The test case must shorten the run.');
            tc.verifyEqual(kgrid.Nt, 2 * tc.Kgrid.Nt);
            tc.verifyNotSameHandle(kb, kgrid);
            tc.verifyClass(sb.p, 'CWSourceMatrix');                    % lazy source cut, not materialised
            tc.verifyEqual(size(sb.p), [n, info.nt]);
            tc.verifyEqual(size(src.p), [n, kgrid.Nt]);
        end

        function test_beam_scales_with_transits(tc)
            p = tc.P; p.grid.water_baseline_time = 'beam';
            [k0, s0, sn0] = water_baseline_box(p, tc.Kgrid, tc.Source, tc.Sensor);
            [~, ~, ~, i1] = water_baseline_time_axis(p, k0, s0, sn0, 1500);
            p.grid.steady_state_transits = 0.5;
            [~, ~, ~, i05] = water_baseline_time_axis(p, k0, s0, sn0, 1500);
            tc.verifyLessThan(i05.nt, i1.nt);
            p.grid.steady_state_transits = 10;          % longer than the head run: capped
            [kb, ~, ~, i10] = water_baseline_time_axis(p, k0, s0, sn0, 1500);
            tc.verifyEqual(i10.nt, k0.Nt);
            tc.verifySameHandle(kb, k0);
        end

        function test_beam_keeps_time_axis_when_fixed(tc)
            p = tc.P; p.grid.water_baseline_time = 'beam';
            cases = {'sim_time_us', 'axisymmetric', 'no_window'};
            for k = 1:numel(cases)
                pk = p; sk = tc.Sensor;
                switch cases{k}
                    case 'sim_time_us',  pk.grid.sim_time_us = 200;
                    case 'axisymmetric', pk.grid.axisymmetric = 1;
                    case 'no_window',    sk = rmfield(sk, 'record_start_index');
                end
                [kb, ~, ~, info] = water_baseline_time_axis(pk, tc.Kgrid, tc.Source, sk, 1500);
                tc.verifyEqual(info.nt, tc.Kgrid.Nt, cases{k});
                tc.verifySameHandle(kb, tc.Kgrid, cases{k});
            end
        end

        function test_bad_mode_errors(tc)
            p = tc.P; p.grid.water_baseline_time = 'short';
            tc.verifyError(@() water_baseline_time_axis(p, tc.Kgrid, tc.Source, tc.Sensor, 1500), ...
                'PRESTUS:waterBaselineTime:mode');
        end
    end

    methods (Test, TestTags = {'physics_axisym', 'water_baseline'})

        function test_beam_time_same_isppa_as_full(tc)
            pf = tc.P; pf.grid.water_baseline_time = 'full';
            pb = tc.P; pb.grid.water_baseline_time = 'beam';
            [k0, s0, sn0] = water_baseline_box(pb, tc.Kgrid, tc.Source, tc.Sensor);   % as in WATER_BASELINE
            [~, ~, ~, info] = water_baseline_time_axis(pb, k0, s0, sn0, 1500);
            tc.assertLessThan(info.nt, 0.9 * tc.Kgrid.Nt, 'The test case must shorten the run.');

            i_full = water_baseline(pf, tc.Kgrid, tc.Source, tc.Sensor);
            i_box  = water_baseline(pb, tc.Kgrid, tc.Source, tc.Sensor);
            tc.verifyEqual(i_box, i_full, 'RelTol', 0.01);

            % Lazy source (no start ramp), as on matlab_cpu/matlab_gpu head runs
            n = nnz(tc.Source.p_mask);
            src = tc.Source;
            src.p = CWSourceMatrix(1e5 * ones(n, 1), zeros(n, 1), 2 * pi * 5e5, tc.Kgrid.dt, tc.Kgrid.Nt);
            i_lazy = water_baseline(pb, tc.Kgrid, src, tc.Sensor);
            tc.verifyEqual(i_lazy, i_full, 'RelTol', 0.01);

            % Negative control: too short to reach the focus in steady state
            ps = pb; ps.grid.steady_state_transits = 0.25;
            i_short = water_baseline(ps, tc.Kgrid, tc.Source, tc.Sensor);
            tc.verifyLessThan(i_short, 0.9 * i_full);
        end
    end
end
