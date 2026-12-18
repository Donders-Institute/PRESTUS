classdef (SharedTestFixtures = {prestus_paths}) test_fit_complex_recording < matlab.unittest.TestCase
% TEST_FIT_COMPLEX_RECORDING  Complex amplitude from k-Wave's recorded window
%
% A steady tone A*cos(w*t + phi) recorded at every point of a small grid:
% the fit returns A*exp(1i*phi), drops the time series, and (quarter-period
% window) sets p_max_all / p_min_all to +/- A in their own type. The GPU case
% repeats the firing-group failure of 14 Dec (cast to class() of a gpuArray)
% on a gpuArray recording; it runs only where a GPU is available.
%
%   Run with:   results = runtests('tests/test_fit_complex_recording.m');

    properties (Constant)
        F  = 500e3;            % tone [Hz]
        DT = 1 / (500e3 * 20); % 20 samples per period
    end

    methods (Test, TestTags = {'unit'})

        function test_tone_amplitude_and_peak_fields(tc)
            [sd, A, phi, win] = tc.recording(@(x) x);
            out = evalc_fit(sd, tc.DT, tc.F, win);
            tc.verifyFalse(isfield(out, 'p'), 'time series dropped');
            tc.verifyEqual(abs(out.p_complex_fit), A(:), 'RelTol', 1e-5);   % single samples
            tc.verifyEqual(angle(out.p_complex_fit), phi(:), 'AbsTol', 1e-5);
            tc.verifyClass(out.p_max_all, 'single');
            tc.verifyEqual(double(out.p_max_all), A, 'RelTol', 1e-5);
            tc.verifyEqual(double(out.p_min_all), -A, 'RelTol', 1e-5);
            tc.verifyEqual(out.p_complex_window, win);
        end

        function test_no_frequency_leaves_the_data(tc)
            sd = tc.recording(@(x) x);
            tc.verifyEqual(fit_complex_recording(sd, tc.DT, [], struct()), sd);
        end

        function test_partial_sensor_mask_errors(tc)
            [sd, ~, ~, win] = tc.recording(@(x) x);
            sd.p_max_all = sd.p_max_all(1:5);
            tc.verifyError(@() evalc_fit(sd, tc.DT, tc.F, win), 'PRESTUS:pComplexMask');
        end

    end

    methods (Test, TestTags = {'acoustic'})

        function test_gpu_recording_keeps_type_and_device(tc)
            tc.assumeTrue(exist('gpuDeviceCount', 'file') > 0 && gpuDeviceCount > 0, 'No GPU.');
            [sd, A, ~, win] = tc.recording(@gpuArray);
            out = evalc_fit(sd, tc.DT, tc.F, win);
            tc.verifyTrue(isa(out.p_max_all, 'gpuArray'), 'p_max_all stays on the GPU');
            tc.verifyEqual(underlyingType(out.p_max_all), 'single');
            tc.verifyEqual(double(gather(out.p_max_all)), A, 'RelTol', 1e-5);
            % Negative control: the form before 14 Dec fails on a gpuArray
            tc.verifyError(@() cast(gather(out.p_max_all), class(sd.p_max_all)), ?MException);
        end

    end

    methods
        function [sd, A, phi, win] = recording(tc, device)
            % 2 x 3 x 4 grid, 2 periods recorded from step 101 on
            sz = [2 3 4];
            n = prod(sz);
            A = reshape(linspace(1e5, 3e5, n), sz);
            phi = reshape(linspace(-2, 2, n), sz);
            start = 101;
            t = ((start - 1) + (0:39)) * tc.DT;
            p = A(:) .* cos(2 * pi * tc.F * t + phi(:));
            sd = struct('p', device(single(p)), 'p_max_all', device(single(zeros(sz))), ...
                'p_min_all', device(single(zeros(sz))));
            win = struct('record_start_index', start, 'p_max_from_fit', true, ...
                'n_samples', 40, 'points_per_period', 20);
        end
    end
end

function out = evalc_fit(sd, dt, f, win)
% fit_complex_recording without its log line
    [~, out] = evalc('fit_complex_recording(sd, dt, f, win)');
end
