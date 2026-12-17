classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_thermal_plot_protocol < matlab.unittest.TestCase
% TEST_THERMAL_PLOT_PROTOCOL  The protocol figure labels the diffusion steps
% the run takes: counted from the schedule after thermal_step_limit, for both
% pulse models and both pulse-resolved step modes, and from the timing block
% when no schedule is given.
%
%   Run with:   results = runtests('tests/test_thermal_plot_protocol.m');

    properties
        base    % one 20 s pulse train (PD 3 s, PRI 10 s) and 10 s cooling
        outdir  % temporary image folder
    end

    properties (Constant)
        DT_MAX = 0.173   % [s] 0.1 dx^2 / max diffusivity at 0.5 mm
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
            tc.outdir = tempname;
            mkdir(tc.outdir);
            p.io = struct('dir_img', tc.outdir, 'output_affix', '');
            p.subject_id = 1;
            p.simulation = struct('medium', 'layered');
            tc.base = p;
        end
    end

    methods (TestMethodTeardown)
        function cleanup(tc)
            if isfolder(tc.outdir), rmdir(tc.outdir, 's'); end
        end
    end

    methods (Test)

        function test_label_counts_final_steps(tc)
            % pulse_resolved: on and off steps of the first PRI = sum of the
            % final schedule's steps there. The 3 s pulse and 7 s gap are
            % recorded in 1 s pieces (post_pt_timestep), each split to
            % ceil(1 / 0.173) = 6 steps at the limit: 18 on, 42 off.
            cases = {0, 0.02, 18, 42; ...     % one step per pulse and gap: split to the limit
                     1, 0.02, 150, 350; ...   % pt_timestep finer than the limit: kept
                     1, 0.5,  18, 42};        % pt_timestep coarser than the limit: split to it
            for k = 1:size(cases, 1)
                p = tc.base;
                p.timing.equal_step_duration = cases{k, 1};
                p.timing.pt_timestep = cases{k, 2};
                s = thermal_step_limit(thermal_schedule(p), tc.DT_MAX);
                lab = thermal_plot_protocol(thermal_parameters(p, true), p, 'Schedule', s);
                want = sprintf('%d on + %d off simulation steps', cases{k, 3}, cases{k, 4});
                tc.verifyEqual(lab, want, sprintf('equal_step_duration %d, pt_timestep %g', cases{k, 1:2}));
            end
        end

        function test_label_train_averaged(tc)
            % train_averaged: no per-pulse steps; the label gives the in-train step
            p = tc.base;
            p.thermal.pulse_model = 'train_averaged';
            s = thermal_step_limit(thermal_schedule(p), tc.DT_MAX);
            lab = thermal_plot_protocol(thermal_parameters(p, true), p, 'Schedule', s);
            tc.verifySubstring(lab, 'train-averaged');
            tc.verifyFalse(contains(lab, ' on + '));
        end

        function test_label_without_schedule(tc)
            % negative control: without a schedule the timing block is used
            % (equal_step_duration 0: one step per pulse and per gap)
            p = tc.base;
            lab = thermal_plot_protocol(thermal_parameters(p, true), p);
            tc.verifyEqual(lab, '1 on + 1 off simulation steps');
        end

    end
end
