classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_water_baseline_jwave_window < matlab.unittest.TestCase
% TEST_WATER_BASELINE_JWAVE_WINDOW  The jwave free-water baseline gets the head run's steady-state window
%
% WATER_BASELINE must hand the sensor (and so sensor.record_start_index) to
% JWAVE_WRAPPER, as ACOUSTIC_STAGE does for the head run. Without it the
% Helmholtz source DFT spanned the start-up ramp and a non-integer number of
% periods, so the baseline read 0.85 of the drive amplitude and every
% Helmholtz run scaled to a free-water ISPPA came out ~1.5x too high.
%
% JWAVE_WRAPPER is replaced by a stub on a temporary path (no Python, no
% simulation) that records what it received. All three jwave solvers are
% checked, since the call does not depend on the solver.
%
%   Run with:   results = runtests('tests/test_water_baseline_jwave_window.m');

    properties
        StubLog
    end

    properties (TestParameter)
        solver = {'helmholtz', 'pseudo_spectral', 'finite_differences'};
    end

    methods (TestMethodSetup)
        function install_stub(tc)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.StubLog = fullfile(tmp.Folder, 'stub_log.mat');
            fid = fopen(fullfile(tmp.Folder, 'jwave_wrapper.m'), 'w');
            fprintf(fid, '%s\n', ...
                'function sensor_data = jwave_wrapper(parameters, kgrid, medium, source, source_labels, sensor, air_mask)', ...
                'n_in = nargin;', ...
                'if nargin < 6, sensor = struct(); end', ...
                sprintf('save(''%s'', ''n_in'', ''sensor'');', tc.StubLog), ...
                'sensor_data.p_max_all = 1e5 * ones(size(source.p_mask));', ...
                'sensor_data.p_min_all = -sensor_data.p_max_all;', ...
                'end');
            fclose(fid);
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(tmp.Folder));
        end
    end

    methods (Test)
        function test_sensor_window_reaches_jwave(tc, solver)
            [p, kgrid, source, sensor] = tc.small_case(solver);
            tc.assertEqual(which('jwave_wrapper'), fullfile(fileparts(tc.StubLog), 'jwave_wrapper.m'));

            isppa = water_baseline(p, kgrid, source, sensor);

            s = load(tc.StubLog);
            tc.verifyGreaterThanOrEqual(s.n_in, 6, 'water_baseline did not pass the sensor to jwave_wrapper');
            tc.verifyTrue(isfield(s.sensor, 'record_start_index'));
            tc.verifyEqual(s.sensor.record_start_index, sensor.record_start_index);
            % negative control: the stub's uniform 100 kPa gives the expected ISPPA
            tc.verifyEqual(isppa, (1e5)^2 / (2 * 1000 * 1500) * 1e-4, 'RelTol', 1e-12);
        end
    end

    methods (Static, Access = private)
        function [p, kgrid, source, sensor] = small_case(solver)
            N = 32; dx = 1e-3; f = 300e3; c = 1500;
            kgrid = kWaveGrid(N, dx, N, dx, N, dx);
            kgrid.makeTime(c, 0.3, 2 * N * dx / c);
            source = struct('p_mask', false(N, N, N));
            source.p_mask(4, 14:18, 14:18) = true;
            source.p = createCWSignals(kgrid.t_array, f, 1e5, 0);
            sensor = struct('mask', true(N, N, N), 'record', {{'p_max_all'}}, ...
                'record_start_index', kgrid.Nt - 40 + 1);

            p = struct();
            p.acoustic_backend = 'jwave';
            p.jwave = struct('solver', solver);
            p.grid = struct('resolution_mm', 1, 'pml_size', 10, 'axisymmetric', 0, 'dims', [N N N]);
            p.simulation = struct('code_type', 'matlab_cpu', 'precision', 'single', 'interactive', 0, ...
                'debug', 0, 'medium', 'water');
            p.io = struct('output_affix', '_wbjw', 'dir_cache', tempdir);
            p.medium_properties.water = struct('sound_speed', c, 'density', 1000, 'alpha_coeff', 0, 'alpha_power', 2);
            p.transducer = struct('type', 'annular', 'trans_pos', [4 16 16], 'focus_pos', [24 16 16], ...
                'freq_hz', f);
        end
    end
end
