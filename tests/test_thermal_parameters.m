classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_thermal_parameters < matlab.unittest.TestCase
% TEST_THERMAL_PARAMETERS  Unit tests for thermal_parameters()
%
%   Run with:   results = runtests('tests/test_thermal_parameters.m');

    methods (TestMethodSetup)
        function setup(tc)
            % Minimal valid timing struct used as base for all tests
            tc.base = struct();
            tc.base.timing.pd              = 0.02;    % 20 ms pulse
            tc.base.timing.pri             = 0.1;     % 100 ms PRI  → DC = 0.2
            tc.base.timing.ptd             = 1.0;     % 1 s pulse train
            tc.base.timing.pt_timestep     = 0.02;
            tc.base.timing.ptri            = 2.0;     % 2 s PTRI
            tc.base.timing.ptrd            = 10.0;    % 10 s total
            tc.base.timing.post_pt_timestep = 1.0;
            tc.base.timing.post_ptri_dur   = 0.0;
            tc.base.timing.equal_step_duration = 0;
            tc.base.modules.run_heating_sims = 1;
            tc.base.thermal = struct();  % thermal_parameters also reads parameters.thermal
        end
    end

    properties
        base  % base parameter struct
    end

    methods (Test, TestTags = {'duty_cycle'})

        function test_duty_cycle(tc)
            p = thermal_parameters(tc.base, true);
            tc.verifyEqual(p.dc, tc.base.timing.pd / tc.base.timing.pri, 'AbsTol', 1e-10);
        end

        function test_prf(tc)
            p = thermal_parameters(tc.base, true);
            tc.verifyEqual(p.prf, 1 / tc.base.timing.pri, 'AbsTol', 1e-10);
        end

    end

    methods (Test, TestTags = {'pulse_counts'})

        function test_pulses_per_train(tc)
            p = thermal_parameters(tc.base, true);
            expected = round(tc.base.timing.ptd / tc.base.timing.pri);
            tc.verifyEqual(p.n_pulses_per_pt, expected);
        end

        function test_ptri_repetitions(tc)
            p = thermal_parameters(tc.base, true);
            expected_reps = round(tc.base.timing.ptrd / tc.base.timing.ptri);
            tc.verifyEqual(p.n_ptri_reps, expected_reps);
        end

    end

    methods (Test, TestTags = {'step_counts'})

        function test_on_off_steps_sum_to_pri(tc)
            % ON + OFF step durations should sum to PRI within one pulse
            p = thermal_parameters(tc.base, true);
            on_dur  = p.pt_on_steps_n  * p.pt_on_steps_dur;
            off_dur = p.pt_off_steps_n * p.pt_off_steps_dur;
            tc.verifyEqual(on_dur + off_dur, tc.base.timing.pri, 'AbsTol', 1e-9);
        end

    end

    methods (Test, TestTags = {'validation'})

        function test_non_integer_protocol_counts_error(tc)
            % pulses per train and trains per PTRD define the protocol: still errors
            p = tc.base;
            p.timing.ptd = 0.15;  % 0.15 / 0.1 = 1.5 pulses
            tc.verifyError(@() thermal_parameters(p, true), 'PRESTUS:thermal:timing');
            p = tc.base;
            p.timing.ptrd = 9.0;  % 9 / 2 = 4.5 trains
            tc.verifyError(@() thermal_parameters(p, true), 'PRESTUS:thermal:timing');
        end

        function test_non_integer_steps_are_fitted(tc)
            % every stepped period (pulse on/off, gap between trains, post-PTRD) that is
            % not a whole number of steps gets the nearest count, stretched to keep its length
            p = tc.base;                              % MR-ARFI protocol: 3 pulses, 30 trains
            p.timing.pd = 0.0255; p.timing.pri = 1.6; p.timing.ptd = 4.8;
            p.timing.ptri = 9.6;  p.timing.ptrd = 288;
            p.timing.post_ptri_dur = 2.5;             % 2.5 / 1 s -> 3 steps (MATLAB rounds half up)
            p.timing.equal_step_duration = 1;         % 25.5 ms / 20 ms -> 1 step
            pt = thermal_parameters(p, true);
            tc.verifyEqual([pt.n_pulses_per_pt, pt.n_ptri_reps], [3, 30]);
            tc.verifyEqual(pt.ptri_off_steps_n, 5);   % 4.8 s / 1 s
            tc.verifyEqual(pt.ptri_off_steps_n * pt.ptri_off_step_dur, 4.8, 'AbsTol', 1e-12);
            tc.verifyEqual(pt.post_ptri_steps_n, 3);
            tc.verifyEqual(pt.post_ptri_steps_n * pt.post_ptri_step_dur, 2.5, 'AbsTol', 1e-12);
            tc.verifyEqual(pt.pt_on_steps_n, 1);
            tc.verifyEqual(pt.pt_on_steps_n * pt.pt_on_steps_dur, 0.0255, 'AbsTol', 1e-12);
            tc.verifyEqual(pt.pt_off_steps_n * pt.pt_off_steps_dur, 1.6 - 0.0255, 'AbsTol', 1e-12);
            % a period shorter than half a step still gets one step
            p.timing.post_ptri_dur = 0.2;
            pt = thermal_parameters(p, true);
            tc.verifyEqual([pt.post_ptri_steps_n, pt.post_ptri_step_dur], [1, 0.2], 'AbsTol', 1e-12);
            % whole multiples keep the requested step (no change for existing protocols)
            pt = thermal_parameters(tc.base, true);
            tc.verifyEqual([pt.ptri_off_steps_n, pt.ptri_off_step_dur], [1, 1.0], 'AbsTol', 1e-12);
        end

        function test_fitted_steps_match_schedule(tc)
            % thermal_parameters and thermal_schedule split a period into the same steps
            p = tc.base;
            p.timing.pd = 0.0255; p.timing.pri = 1.6; p.timing.ptd = 4.8;
            p.timing.ptri = 9.6;  p.timing.ptrd = 19.2; p.timing.post_ptri_dur = 2.5;
            p.thermal.pulse_model = 'pulse_resolved';
            p.transducer = struct('freq_hz', 5e5, 'timing_offset_s', 0, 'timing', struct());
            pt = thermal_parameters(p, true);
            s = thermal_schedule(p, 1);
            tc.verifyEqual(sum(s.dur), pt.ptrd + pt.post_ptri_dur, 'AbsTol', 1e-9);
            gap = ~s.fine & s.t0 < pt.ptri - 1e-9;          % coarse steps of the first gap
            tc.verifyEqual(nnz(gap), pt.ptri_off_steps_n);
            tc.verifyEqual(s.dur(gap), repmat(pt.ptri_off_step_dur, nnz(gap), 1), 'AbsTol', 1e-12);
        end

    end

    methods (Test, TestTags = {'ramp'})

        function test_ramp_factor_matches_ipa(tc)
            % the heat factor equals the Ipa factor of COMPUTE_RAMP_FACTOR, for both
            % shapes; the envelope is 0 at the edges and 1 on the plateau
            for shape = {'linear', 'tukey'}
                b = tc.base;
                b.timing.pulse_ramp_dur = 0.004;
                b.timing.pulse_ramp_shape = shape{1};
                p = thermal_parameters(b, true);
                tc.verifyEqual(p.ramp_eta, compute_ramp_factor(0.02, 0.004, shape{1}), 'AbsTol', 1e-12, shape{1});
                tc.verifyEqual(p.dc_eff, p.dc * p.ramp_eta, 'AbsTol', 1e-12);
                tc.verifyEqual(p.ramp_env([0 0.01 0.02]), [0 1 0], 'AbsTol', 1e-12, shape{1});
            end
        end

        function test_ramp_shape_default_is_tukey(tc)
            % timing.pulse_ramp_shape missing or empty: tukey, as the Nexus default
            % (overlay.yaml) and COMPUTE_RAMP_FACTOR's own default; 'linear' still differs
            b = tc.base;
            b.timing.pulse_ramp_dur = 0.004;
            tc.verifyEqual(thermal_parameters(b, true).ramp_eta, compute_ramp_factor(0.02, 0.004, 'tukey'), 'AbsTol', 1e-12);
            tc.verifyEqual(compute_ramp_factor(0.02, 0.004), compute_ramp_factor(0.02, 0.004, 'tukey'));
            b.timing.pulse_ramp_shape = '';
            tc.verifyEqual(thermal_parameters(b, true).ramp_eta, compute_ramp_factor(0.02, 0.004, 'tukey'), 'AbsTol', 1e-12);
            b.timing.pulse_ramp_shape = 'linear';
            tc.verifyNotEqual(thermal_parameters(b, true).ramp_eta, compute_ramp_factor(0.02, 0.004, 'tukey'));
        end

        function test_no_ramp_is_rectangular(tc)
            p = thermal_parameters(tc.base, true);
            tc.verifyEqual(p.ramp_eta, 1);
            tc.verifyEqual(p.dc_eff, p.dc);
            b = tc.base;
            b.timing.pulse_ramp_dur = 0;
            tc.verifyEqual(thermal_parameters(b, true).ramp_eta, 1);
        end

        function test_ramp_and_timing_errors(tc)
            b = tc.base;
            b.timing.pulse_ramp_dur = 0.011;          % 2 x 11 ms > 20 ms PD
            tc.verifyError(@() thermal_parameters(b, true), 'PRESTUS:thermal:ramp');
            b = tc.base;
            b.timing.pulse_ramp_dur = 0.002;
            b.timing.pulse_ramp_shape = 'sigmoid';
            tc.verifyError(@() thermal_parameters(b, true), 'PRESTUS:thermal:ramp');
            b = tc.base;
            b.timing.pd = 0.2;                        % PD > PRI
            tc.verifyError(@() thermal_parameters(b, true), 'PRESTUS:thermal:timing');
            b = tc.base;
            b.timing.ptd = 3;                         % PTD > PTRI
            tc.verifyError(@() thermal_parameters(b, true), 'PRESTUS:thermal:timing');
        end

    end

end
