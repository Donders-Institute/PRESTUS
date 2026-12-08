classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_check_run_settings < matlab.unittest.TestCase
% TEST_CHECK_RUN_SETTINGS  The pre-run settings check stops runs that a later stage would stop.
%
% Thermal timing: pulses per train (PTD/PRI) and train repetitions (PTRD/PTRI) that are not whole
% numbers must fail; periods THERMAL_PARAMETERS fits to whole time steps (ON/OFF steps, PTRI-OFF
% and post-PTRD steps) pass; a valid protocol passes, and heating off skips the check (negative
% control). ISPPA baseline:
% every run_water_baseline value with and without a calibration ISPPA; only 0 without a
% calibration fails. Multi-transducer and BabelBrain runs and path.acoustic_input skip it.
% Output folder: a not yet existing folder under a writable parent passes.
% Pulse ramp: checked with heating off; a ramp that fits passes, one longer than half of
% timing.pd or of a transducer's own pd fails (with the seconds hint when it fits as ms), and
% no ramp (0 or unset) adds no check (negative control).
%
% Run with:   results = runtests('tests/test_check_run_settings.m');

    properties
        base
    end

    methods (TestMethodSetup)
        function make_base(tc)
            root = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            p = make_minimal_parameters(fullfile(root, 'sim'));
            p.modules.run_heating_sims = 0;
            p.transducer(1).target_isppa_wcm2 = NaN;
            tc.base = p;
        end
    end

    methods (Test)
        function valid_protocol_passes(tc)
            p = tc.heating(valid_timing());
            checks = run_quiet(p);
            tc.verifyTrue(any(strcmp({checks.name}, 'thermal timing')));
            tc.verifyTrue(all([checks.ok]));
        end

        function non_integer_counts_fail_fitted_steps_pass(tc)
            % field -> value that makes one count fractional, equal_step_duration, must fail
            cases = {
                'ptd',              2.1,  0, true     % pulses per train: defines the protocol
                'ptrd',             41,   0, true     % train repetitions: defines the protocol
                'pt_timestep',      0.03, 1, false    % ON/OFF steps: fitted (THERMAL_PARAMETERS)
                'post_pt_timestep', 0.3,  0, false    % PTRI-OFF steps: fitted
                'post_ptri_dur',    2.5,  0, false    % post-PTRD steps: fitted
            };
            for k = 1:size(cases, 1)
                t = valid_timing();
                t.(cases{k, 1}) = cases{k, 2};
                t.equal_step_duration = cases{k, 3};
                p = tc.heating(t);
                if cases{k, 4}
                    tc.verifyError(@() run_quiet(p), 'prestus:invalidRunSettings', cases{k, 1});
                else
                    c = pick(run_quiet(p), 'thermal timing');
                    tc.verifyNotEmpty(c, cases{k, 1});
                    tc.verifyTrue(c.ok, cases{k, 1});
                end
            end
        end

        function heating_off_skips_timing(tc)
            p = tc.base;
            p.timing.pd = 0;   % invalid, but no thermal stage
            checks = run_quiet(p);
            tc.verifyFalse(any(strcmp({checks.name}, 'thermal timing')));
        end

        function isppa_baseline_every_mode(tc)
            % run_water_baseline, calibration ISPPA (NaN = none), should fail?
            cases = {
                'auto', NaN, false
                'auto', 30,  false
                1,      NaN, false
                0,      30,  false
                0,      NaN, true
            };
            for k = 1:size(cases, 1)
                p = tc.base;
                p.transducer(1).target_isppa_wcm2 = 20;
                p.modules.run_water_baseline = cases{k, 1};
                p.transducer(1).tx_calibration = struct('isppa_wcm2', cases{k, 2});
                what = sprintf('case %d', k);
                if cases{k, 3}
                    tc.verifyError(@() run_quiet(p), 'prestus:invalidRunSettings', what);
                else
                    checks = run_quiet(p);
                    tc.verifyTrue(any(strcmp({checks.name}, 'ISPPA baseline')), what);
                end
            end
        end

        function isppa_baseline_not_checked_where_it_does_not_apply(tc)
            p = tc.base;
            p.transducer(1).target_isppa_wcm2 = 20;
            p.modules.run_water_baseline = 0;
            p.transducer(1).tx_calibration = struct('isppa_wcm2', NaN);
            variants = {
                @(q) setfield(q, 'acoustic_backend', 'babelbrain')
                @(q) setfield(q, 'path', setfield(q.path, 'acoustic_input', '/x/p.nii.gz'))
                @(q) setfield(q, 'modules', setfield(q.modules, 'run_acoustic_sims', 0))
                @(q) setfield(q, 'transducer', [q.transducer, q.transducer])
            };
            for k = 1:numel(variants)
                q = variants{k}(p);
                checks = run_quiet(q);
                tc.verifyFalse(any(strcmp({checks.name}, 'ISPPA baseline')), sprintf('variant %d', k));
            end
        end

        function pulse_ramp_every_case(tc)
            % {ramp, timing.pd, transducer(1).timing.pd or [], ok, message part}
            cases = {
                0.004, 0.02,  [],    true,  ''
                0.01,  0.02,  [],    true,  ''              % rise + fall = pd exactly
                15,    0.047, [],    false, 'set 0.015'     % the ms typo
                0.03,  0.047, [],    false, 'rise + fall'   % too long in seconds
                0.004, 0.02,  0.006, false, 'transducer(1).timing.pd'
                -1,    0.02,  [],    false, 'non-negative'
                };
            for k = 1:size(cases, 1)
                [ramp, pd, pd1, ok, part] = cases{k, :};
                p = tc.base;                                % heating off
                p.timing.pd = pd;
                p.timing.pulse_ramp_dur = ramp;
                if ~isempty(pd1)
                    p.transducer(1).timing = struct('pd', pd1);
                end
                what = sprintf('case %d', k);
                if ok
                    c = pick(run_quiet(p), 'pulse ramp');
                    tc.verifyNotEmpty(c, what);
                    tc.verifyTrue(c.ok, what);
                else
                    tc.verifyError(@() run_quiet(p), 'prestus:invalidRunSettings', what);
                    try
                        run_quiet(p);
                    catch err
                        tc.verifySubstring(err.message, part, what);
                    end
                end
            end
        end

        function no_ramp_adds_no_check(tc)
            for ramp = {0, []}
                p = tc.base;
                p.timing.pd = 0.02;
                p.timing.pulse_ramp_dur = ramp{1};
                tc.verifyEmpty(pick(run_quiet(p), 'pulse ramp'));
            end
        end

        function new_output_folder_under_writable_parent_passes(tc)
            p = tc.base;
            p.path.sim = fullfile(p.path.sim, 'not', 'yet', 'there');
            checks = run_quiet(p);
            c = checks(strcmp({checks.name}, 'output folder'));
            tc.verifyNotEmpty(c);
            tc.verifyTrue(c.ok);
        end
    end

    methods
        function p = heating(tc, timing)
            p = tc.base;
            p.modules.run_heating_sims = 1;
            f = fieldnames(timing);
            for k = 1:numel(f)
                p.timing.(f{k}) = timing.(f{k});
            end
        end
    end
end

function t = valid_timing()
    % 20 ms pulses at 5 Hz for 2 s, every 4 s for 40 s, then 2 s of cooling
    t = struct('pd', 0.02, 'pri', 0.2, 'ptd', 2, 'pt_timestep', 0.02, ...
        'ptri', 4, 'ptrd', 40, 'post_pt_timestep', 1, 'post_ptri_dur', 2, ...
        'equal_step_duration', 0, 'pulse_ramp_dur', 0);
end

function c = pick(checks, name)
    c = checks(strcmp({checks.name}, name));
end

function checks = run_quiet(p)
    [~, checks] = evalc('check_run_settings(p)');
end
