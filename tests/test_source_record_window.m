classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'water'}) test_source_record_window < matlab.unittest.TestCase
% TEST_SOURCE_RECORD_WINDOW  SOURCE_SENSOR_SETUP stops when the steady-state window does not fit.
%
%   Regression test: a fixed duration (grid.sim_time_us) shorter than the
%   steady-state window gave a negative sensor.record_start_index, which
%   k-Wave rejected only when the solver started. Covers both duration
%   modes (fixed, domain transits) and a window that fits (control), on the
%   small water test grid.
%
%   Run with:   results = runtests('tests/test_source_record_window.m');

    methods (Test, TestTags = {'source'})

        function test_window_that_fits_starts_inside_run(tc)
            p = tc.params('fits');
            p.grid.sim_time_us = 40;                % 10 periods at 250 kHz
            p.grid.steady_state_num_periods = 3;
            [kgrid, ~, sensor] = source_sensor_setup(p, 1500, p.transducer(1).trans_pos, ...
                p.transducer(1).focus_pos, [], 1500);
            tc.verifyGreaterThanOrEqual(sensor.record_start_index, 1);
            tc.verifyLessThanOrEqual(sensor.record_start_index, kgrid.Nt);
        end

        function test_fixed_duration_shorter_than_window_errors(tc)
            p = tc.params('fixed');
            p.grid.sim_time_us = 3;                 % 3 periods at the fixture's 250 kHz = 12 us
            p.grid.steady_state_num_periods = 3;
            tc.verifyError(@() source_sensor_setup(p, 1500, p.transducer(1).trans_pos, ...
                p.transducer(1).focus_pos, [], 1500), 'source_sensor_setup:recordWindow');
        end

        function test_transit_duration_shorter_than_window_errors(tc)
            p = tc.params('transit');
            if isfield(p.grid, 'sim_time_us'); p.grid = rmfield(p.grid, 'sim_time_us'); end
            p.grid.steady_state_num_periods = 1e4;  % far longer than any transit-based run
            tc.verifyError(@() source_sensor_setup(p, 1500, p.transducer(1).trans_pos, ...
                p.transducer(1).focus_pos, [], 1500), 'source_sensor_setup:recordWindow');
        end

    end

    methods (Access = private)

        function p = params(~, tag)
            d = fullfile(tempdir, ['prestus_test_record_window_', tag]);
            p = make_minimal_parameters(d);
            p.grid.dims = p.grid.default_dims;
            p.io.dir_cache = d;
            if ~isfolder(d), mkdir(d); end
            p.io.overwrite_files = 'always';
            p.io.save_source_matrices = 0;
        end

    end
end
