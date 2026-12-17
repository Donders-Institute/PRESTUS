classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_check_p_complex_recording < matlab.unittest.TestCase
% TEST_CHECK_P_COMPLEX_RECORDING  The io.save_p_complex recording stops before k-Wave when too large.
%
% Sizes from the nexus_demo multitx run (9 Dec): a 486 x 448 x 500 grid at
% 0.5 mm recorded 36 samples per point for one frequency, 3.9e9 values,
% and failed after the time loop on the GPU array limit (2^31 - 1). The same
% setup at 0.75 mm (~32e6 points x 25 samples) ran.
%
%   results = runtests('tests/test_check_p_complex_recording.m');

    methods (Test)

        function test_demo_run_stops_for_one_frequency(tc)
            tc.verifyError(@() check_p_complex_recording(486*448*500, 36, 'single', 1), ...
                'PRESTUS:pComplexTooLarge');
        end

        function test_coarser_grid_passes(tc)
            % negative control: the run that worked
            gb = check_p_complex_recording(32e6, 25, 'single', 1);
            tc.verifyEqual(gb, 32e6 * 25 * 4 / 1e9, 'RelTol', 1e-12);
        end

        function test_double_precision_counts_twice(tc)
            n = 1.5e9 / 4;     % x 4 samples = 1.5e9 values: 6 GB single, 12 GB double
            tc.verifyWarningFree(@() check_p_complex_recording(n, 4, 'single', 1));
            tc.verifyError(@() check_p_complex_recording(n, 4, 'double', 1), ...
                'PRESTUS:pComplexTooLarge');
        end

        function test_message_names_the_remedy_per_window(tc)
            one  = error_message(@() check_p_complex_recording(1e8, 40, 'single', 1));
            many = error_message(@() check_p_complex_recording(1e8, 40, 'single', 3));
            tc.verifySubstring(one, 'last quarter period');
            tc.verifyFalse(contains(one, 'steady_state_num_periods'), ...
                'fewer periods do not shrink a quarter-period window');
            tc.verifySubstring(many, 'grid.steady_state_num_periods');
            tc.verifySubstring(one, 'grid.acoustic_fov_diameter_mm');
        end

        function test_limits_at_the_boundary(tc)
            tc.verifyWarningFree(@() check_p_complex_recording(2e9 / 4, 4, 'single', 1));  % 8.0 GB
            tc.verifyError(@() check_p_complex_recording(2e9 / 4 + 1, 4, 'single', 1), ...
                'PRESTUS:pComplexTooLarge');
            tc.verifyError(@() check_p_complex_recording(1, 1, 'half', 1), ...
                'MATLAB:validators:mustBeMember');
        end

    end
end

function msg = error_message(f)
    msg = '';
    try
        f();
    catch ME
        msg = ME.message;
    end
end
