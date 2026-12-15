classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_thermal_step_limit < matlab.unittest.TestCase
% TEST_THERMAL_STEP_LIMIT  Unit tests for thermal_step_limit(): pulse-train
% segments are split into steps no longer than the diffusion step limit, for
% both pulse models and both pulse-resolved step modes; segments outside
% pulse trains are left alone.
%
%   Run with:   results = runtests('tests/test_thermal_step_limit.m');

    properties
        base  % one 20 s pulse train (PD 3 s, PRI 10 s) and 10 s cooling
    end

    properties (Constant)
        DT_MAX = 0.173   % [s] 0.1 dx^2 / max diffusivity at 0.5 mm (pulse-model benchmark)
    end

    methods (TestMethodSetup)
        function setup(tc)
            p = struct();
            p.timing.pd               = 3;
            p.timing.pri              = 10;
            p.timing.ptd              = 20;
            p.timing.ptri             = 20;
            p.timing.ptrd             = 20;
            p.timing.pt_timestep      = 0.02;
            p.timing.post_pt_timestep = 1.0;
            p.timing.post_ptri_dur    = 10;
            p.timing.equal_step_duration = 0;
            p.modules.run_heating_sims = 1;
            p.thermal = struct('pulse_model', 'pulse_resolved');
            p.transducer = struct('freq_hz', 5e5);
            tc.base = p;
        end
    end

    methods (Test)

        function test_every_mode_respects_limit(tc)
            % all pulse models x step modes: no in-train step exceeds dt_max,
            % durations and out-of-train steps are unchanged
            cases = {'pulse_resolved', 0, 0.02; 'pulse_resolved', 1, 0.02; ...
                     'pulse_resolved', 1, 0.5;  'train_averaged', 0, 0.02};
            for k = 1:size(cases, 1)
                p = tc.base;
                p.thermal.pulse_model = cases{k, 1};
                p.timing.equal_step_duration = cases{k, 2};
                p.timing.pt_timestep = cases{k, 3};
                s0 = thermal_schedule(p);
                s = thermal_step_limit(s0, tc.DT_MAX);
                lab = sprintf('%s, equal_step_duration %d, pt_timestep %g', cases{k, :});
                tc.verifyLessThanOrEqual(max(s.step_dur(s.fine)), tc.DT_MAX * (1 + 1e-9), lab);
                tc.verifyEqual(s.dur, s0.dur, lab);
                tc.verifyEqual(s.n_steps(~s.fine), s0.n_steps(~s0.fine), lab);
                tc.verifyEqual(s.total_steps, sum(s.n_steps), lab);
                tc.verifyEqual(s.step_dur, s.dur ./ s.n_steps, 'AbsTol', 1e-12, lab);
            end
        end

        function test_default_steps_split(tc)
            % equal_step_duration 0: each 3 s pulse and 7 s gap is recorded in 1 s
            % segments (post_pt_timestep), each split into ceil(1/0.173) = 6 steps:
            % 2 pulses x 3 x 6 = 36 and 2 gaps x 7 x 6 = 84 steps
            s = thermal_step_limit(thermal_schedule(tc.base), tc.DT_MAX);
            on = s.fine & any(s.active, 2);
            off = s.fine & ~any(s.active, 2);
            tc.verifyEqual(unique(s.n_steps(s.fine)), 6);
            tc.verifyEqual([sum(s.n_steps(on)), sum(s.n_steps(off))], [36, 84]);
        end

        function test_finer_pt_timestep_kept(tc)
            % negative control: 20 ms steps are already below dt_max and stay unchanged
            p = tc.base;
            p.timing.equal_step_duration = 1;
            s0 = thermal_schedule(p);
            s = thermal_step_limit(s0, tc.DT_MAX);
            tc.verifyEqual(s.n_steps, s0.n_steps);
            tc.verifyEqual(s.total_steps, s0.total_steps);
        end

        function test_short_pulses_unchanged(tc)
            % negative control: pulses and gaps shorter than dt_max keep one step each
            p = tc.base;
            p.timing.pd = 0.06;  p.timing.pri = 0.2;
            s0 = thermal_schedule(p);
            s = thermal_step_limit(s0, tc.DT_MAX);
            tc.verifyEqual(s.n_steps, s0.n_steps);
        end

        function test_bad_dt_max(tc)
            s = thermal_schedule(tc.base);
            for bad = {0, -1, NaN, Inf, [0.1 0.2]}
                tc.verifyError(@() thermal_step_limit(s, bad{1}), 'thermal_step_limit:dtMax');
            end
        end
    end
end
