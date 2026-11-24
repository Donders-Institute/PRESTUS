classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_check_run_settings < matlab.unittest.TestCase
% TEST_CHECK_RUN_SETTINGS  The pre-run settings check stops runs that a later stage would stop.
%
% Thermal timing: each step count THERMAL_PARAMETERS requires to be whole (ON/OFF steps, pulses
% per train, train repetitions, PTRI-OFF and post-PTRD steps) is broken once and must fail; a
% valid protocol passes, and heating off skips the check (negative control). ISPPA baseline:
% every run_water_baseline value with and without a calibration ISPPA; only 0 without a
% calibration fails. Multi-transducer and BabelBrain runs and path.acoustic_input skip it.
% Output folder: a not yet existing folder under a writable parent passes.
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

        function every_non_integer_step_count_fails(tc)
            % field -> value that makes one step count fractional
            broken = {
                'pt_timestep',      0.03, 1    % ON/OFF steps (equal_step_duration 1)
                'ptd',              2.1,  0    % pulses per train
                'ptrd',             41,   0    % train repetitions
                'post_pt_timestep', 0.3,  0    % PTRI-OFF steps
                'post_ptri_dur',    2.5,  0    % post-PTRD steps
            };
            for k = 1:size(broken, 1)
                t = valid_timing();
                t.(broken{k, 1}) = broken{k, 2};
                t.equal_step_duration = broken{k, 3};
                p = tc.heating(t);
                tc.verifyError(@() run_quiet(p), 'prestus:invalidRunSettings', broken{k, 1});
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

function checks = run_quiet(p)
    [~, checks] = evalc('check_run_settings(p)');
end
