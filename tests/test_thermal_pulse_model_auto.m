classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_thermal_pulse_model_auto < matlab.unittest.TestCase
% TEST_THERMAL_PULSE_MODEL_AUTO  thermal.pulse_model 'auto' keeps the
% pulse-resolved schedule when it takes at most 1.25 times the diffusion steps
% of train-averaging (after thermal_step_limit), else train-averages. Protocols
% and step limit of the pulse-model benchmark (PRESTUS_dev
% figures/thermal_pulse_model): one 80 s train at duty cycle 0.3, 80 s cooling,
% 0.5 mm grid (dt_max 0.173 s).
%
%   Run with:   results = runtests('tests/test_thermal_pulse_model_auto.m');

    properties
        base
    end

    properties (Constant)
        DT_MAX = 0.173   % [s] 0.1 dx^2 / max diffusivity at 0.5 mm
    end

    methods (TestMethodSetup)
        function setup(tc)
            p = struct();
            p.timing.pd               = 0.3;
            p.timing.pri              = 1;
            p.timing.ptd              = 80;
            p.timing.ptri             = 80;
            p.timing.ptrd             = 80;
            p.timing.pt_timestep      = 0.02;
            p.timing.post_pt_timestep = 1.0;
            p.timing.post_ptri_dur    = 80;
            p.timing.equal_step_duration = 0;
            p.thermal = struct('pulse_model', 'auto');
            p.transducer = struct('freq_hz', 5e5);
            tc.base = p;
        end
    end

    methods (Test)

        function test_choice_follows_step_ratio(tc)
            % Benchmark step counts: train-averaged 560 at every PD; pulse-
            % resolved 880 (PD 60 ms), 640 (0.3 s), 624 (1.5 s), 560 (3 s).
            cases = {0.06, 0.2,  880, 'train_averaged'; ...
                     0.3,  1,    640, 'pulse_resolved'; ...
                     1.5,  5,    624, 'pulse_resolved'; ...
                     3,    10,   560, 'pulse_resolved'};
            for k = 1:size(cases, 1)
                p = tc.base;
                p.timing.pd  = cases{k, 1};
                p.timing.pri = cases{k, 2};
                s = thermal_schedule(p, 1, DtMax=tc.DT_MAX);
                msg = sprintf('PD %g s', cases{k, 1});
                tc.verifyEqual(s.pulse_model, cases{k, 4}, msg);
                tc.verifyEqual(s.auto.steps_averaged, 560, msg);
                tc.verifyEqual(s.auto.steps_resolved, cases{k, 3}, msg);
                tc.verifyEqual(s.auto.ratio, cases{k, 3} / 560, 'AbsTol', 1e-12, msg);
                tc.verifyEqual(s.auto.max_ratio, 1.25, msg);
                % the returned schedule is the chosen model's, before the step limit
                tc.verifyEqual(thermal_step_limit(s, tc.DT_MAX).total_steps, ...
                    ifelse(strcmp(cases{k, 4}, 'pulse_resolved'), cases{k, 3}, 560), msg);
            end
        end

        function test_matches_explicit_model(tc)
            % 'auto' returns the same segments as setting the chosen model
            for pd = [0.06, 3]
                p = tc.base;
                p.timing.pd = pd;  p.timing.pri = pd / 0.3;
                s = thermal_schedule(p, 1, DtMax=tc.DT_MAX);
                q = p;  q.thermal.pulse_model = s.pulse_model;
                r = thermal_schedule(q, 1);
                tc.verifyEqual(s.t0, r.t0);
                tc.verifyEqual(s.n_steps, r.n_steps);
                tc.verifyEqual(s.weight, r.weight);
                tc.verifyFalse(isfield(r, 'auto'), 'explicit models carry no auto record');
            end
        end

        function test_auto_is_the_default(tc)
            p = tc.base;
            p.thermal = struct();
            s = thermal_schedule(p, 1, DtMax=tc.DT_MAX);
            tc.verifyTrue(isfield(s, 'auto'));
            tc.verifyEqual(s.pulse_model, 'pulse_resolved');
        end

        function test_without_step_limit_placeholder(tc)
            % Planning and plots have no grid: train-averaged placeholder,
            % decided later in the thermal stage
            s = thermal_schedule(tc.base, 1);
            tc.verifyEqual(s.pulse_model, 'train_averaged');
            tc.verifyTrue(isnan(s.auto.ratio));
            tc.verifySubstring(s.auto.reason, 'thermal stage');
        end

        function test_interleaved_async_resolves(tc)
            p = tc.base;
            p.timing.async_schedule = 'pulses';
            p.transducer = struct('freq_hz', {5e5, 5e5});
            s = thermal_schedule(p, 2, DtMax=tc.DT_MAX);
            tc.verifyEqual(s.pulse_model, 'pulse_resolved');
            tc.verifySubstring(s.auto.reason, 'async');
            tc.verifyTrue(isnan(s.auto.ratio));
        end

        function test_custom_overlap_resolves(tc)
            % Custom schedule, two transducers at one frequency with partly
            % overlapping pulses: 'auto' resolves the pulses and keeps the
            % interference terms
            p = tc.base;
            p.timing.async_schedule = 'custom';
            p.transducer = struct('freq_hz', {5e5, 5e5}, 'timing_offset_s', {0, 0.1});
            s = thermal_schedule(p, 2, DtMax=tc.DT_MAX);
            tc.verifyEqual(s.pulse_model, 'pulse_resolved');
            tc.verifyNotEmpty(s.overlap.pairs);
        end

        function test_unknown_model_errors(tc)
            % negative control: the model name is still validated
            p = tc.base;
            p.thermal.pulse_model = 'automatic';
            tc.verifyError(@() thermal_schedule(p, 1, DtMax=tc.DT_MAX), 'thermal_schedule:pulseModel');
        end

    end
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end
