classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_prestus_check_install < matlab.unittest.TestCase
% TEST_PRESTUS_CHECK_INSTALL  The optional-environment rows of the installation check.
%
% PRESTUS_CHECK_INSTALL reports the BabelBrain, jwave, PlanTUS and TUS_entry
% environments: a configured key is checked as the run resolves it, else the
% environments are searched by name and a found one lists the config lines
% that select it. The environments here are fake: shell scripts in a
% temporary folder that print what the probe of a real interpreter prints.
% Negative controls: a configured path without an interpreter, an
% interpreter that fails or cannot start, and an environment with another name.
%
%   results = runtests('tests/test_prestus_check_install.m');

    properties
        tmp
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.assumeFalse(ispc, 'The fake interpreters are shell scripts.');
            fx = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.tmp = fx.Folder;
        end
    end

    methods (Test)
        function environment_rows_can_be_skipped(tc)
            checks = prestus_check_install(Quiet=true, Nexus=false, Environments=false);
            tc.verifyFalse(any(contains({checks.name}, {'BabelBrain', 'jwave', 'PlanTUS', 'TUS_entry'})));
            tc.verifyTrue(isfield(checks, 'config'));
        end

        function all_environment_rows_reported(tc)
            checks = run_check(tc, struct(), {});
            for name = env_row_names()
                tc.verifyEqual(nnz(strcmp({checks.name}, name{1})), 1, name{1});
            end
            % jax has no CUDA build for macOS: the GPU row only off macOS
            tc.verifyEqual(nnz(strcmp({checks.name}, 'jwave, GPU environment (jwave backend)')), ...
                double(~ismac));
            tc.verifyFalse(any([checks(contains({checks.name}, 'jwave')).required]));
        end

        function configured_environment_ok(tc)
            env = make_env(tc, 'bb', 'python', ok_probe());
            cfg.babelbrain.python_env = env;
            c = row(run_check(tc, cfg, {}), 'BabelBrain (acoustic/thermal backend)');
            tc.verifyTrue(c.ok);
            tc.verifySubstring(c.detail, 'babelbrain.python_env');
            tc.verifyEmpty(c.config);
            tc.verifyEmpty(c.fix);
        end

        function configured_environment_missing_module(tc)
            env = make_env(tc, 'bb', 'python', probe_text({'BabelViscoFDTD'}));
            cfg.babelbrain.python_env = env;
            c = row(run_check(tc, cfg, {}), 'BabelBrain (acoustic/thermal backend)');
            tc.verifyFalse(c.ok);
            tc.verifySubstring(c.detail, 'BabelViscoFDTD');
            tc.verifyNotEmpty(c.fix);
        end

        function configured_path_without_interpreter(tc)
            cfg.babelbrain.python_env = fullfile(tc.tmp, 'does_not_exist');
            c = row(run_check(tc, cfg, {}), 'BabelBrain (acoustic/thermal backend)');
            tc.verifyFalse(c.ok);
            tc.verifySubstring(c.detail, 'no interpreter there');
        end

        function found_environment_lists_config(tc)
            env = make_env(tc, 'jwave_env', 'python3', ok_probe());
            c = row(run_check(tc, struct(), {env}), 'jwave (jwave backend)');
            tc.verifyTrue(c.ok);
            tc.verifyEqual(c.config, {sprintf('jwave.python_env: ''%s''', env)});
        end

        function environment_with_other_name_ignored(tc)
            env = make_env(tc, 'other_env', 'python3', ok_probe());
            c = row(run_check(tc, struct(), {env}), 'jwave (jwave backend)');
            tc.verifyFalse(c.ok);
            tc.verifyEqual(c.detail, 'not found');
            tc.verifySubstring(c.fix, 'jwave_env');
        end

        function failing_interpreter_reported(tc)
            env = make_env(tc, 'jwave_env', 'python3', 'echo "Segmentation fault"; exit 3');
            c = row(run_check(tc, struct(), {env}), 'jwave (jwave backend)');
            tc.verifyFalse(c.ok);
            tc.verifySubstring(c.detail, 'working interpreter (exit 3');
        end

        function interpreter_that_cannot_start_reported(tc)
            env = make_env(tc, 'jwave_env', 'python3', ok_probe(), false);   % not executable
            c = row(run_check(tc, struct(), {env}), 'jwave (jwave backend)');
            tc.verifyFalse(c.ok);
            tc.verifySubstring(c.detail, 'working interpreter');
        end

        function gpu_environment_separate(tc)
            tc.assumeFalse(ismac, 'No jwave GPU row on macOS.');
            env = make_env(tc, 'jwave_env_gpu', 'python3', ok_probe());
            checks = run_check(tc, struct(), {env});
            tc.verifyTrue(row(checks, 'jwave, GPU environment (jwave backend)').ok);
            tc.verifyFalse(row(checks, 'jwave (jwave backend)').ok);
        end

        function plantus_reports_check_dependencies(tc)
            % plantus_common.check_dependencies lines are 'what: how to fix'; the row names the what
            script = fullfile(tc.tmp, 'PlanTUS');
            mkdir(fullfile(script, 'code'));
            fclose(fopen(fullfile(script, 'code', 'PlanTUS.py'), 'w'));
            env = make_env(tc, 'simnibs_env_x', 'python', probe_text({ ...
                'Python module ''vtk'': pip install vtk into the env at placement.plantus.env_path'}));
            cfg.placement.plantus.script_path = script;
            cfg.placement.plantus.env_path = env;
            c = row(run_check(tc, cfg, {}), 'PlanTUS (placement)');
            tc.verifyFalse(c.ok);
            tc.verifySubstring(c.detail, 'Python module ''vtk''');
            tc.verifyFalse(contains(c.detail, 'pip install'));
        end

        function plantus_without_code(tc)
            cfg.placement.plantus.script_path = fullfile(tc.tmp, 'no_plantus');
            c = row(run_check(tc, cfg, {}), 'PlanTUS (placement)');
            tc.verifyFalse(c.ok);
            tc.verifySubstring(c.detail, 'PlanTUS.py');
        end

        function tus_entry_found_by_name(tc)
            env = make_env(tc, 'tus_entry', 'Rscript', ok_probe());
            c = row(run_check(tc, struct(), {env}), 'TUS_entry (placement)');
            tc.verifyTrue(c.ok);
            tc.verifyEqual(c.config, {sprintf('placement.tus_entry.env_path: ''%s''', env)});
        end

        function tus_entry_missing_r_package(tc)
            env = make_env(tc, 'tus_entry', 'Rscript', probe_text({'oro.nifti'}));
            c = row(run_check(tc, struct(), {env}), 'TUS_entry (placement)');
            tc.verifyFalse(c.ok);
            tc.verifySubstring(c.detail, 'oro.nifti');
        end

        function report_prints_config_lines(tc)
            env = make_env(tc, 'jwave_env', 'python3', ok_probe());
            out = evalc('prestus_check_install(Nexus=false, EnvDirs={env});');
            tc.verifySubstring(out, sprintf('jwave.python_env: ''%s''', env));
            tc.verifySubstring(out, 'To use it, set in the config');
        end
    end
end

function checks = run_check(~, cfg, env_dirs)
    checks = prestus_check_install(Quiet=true, Nexus=false, Config=cfg, EnvDirs=env_dirs);
end

function c = row(checks, name)
    c = checks(strcmp({checks.name}, name));
    assert(isscalar(c), 'no single row named %s', name);
end

function names = env_row_names()
    names = {'BabelBrain (acoustic/thermal backend)', 'jwave (jwave backend)', ...
        'PlanTUS (placement)', 'TUS_entry (placement)'};
end

function body = ok_probe()
    body = probe_text({});
end

function body = probe_text(missing)
% Shell lines that print what a probe prints: missing items, then the end marker.
    body = '';
    for k = 1:numel(missing)
        body = [body sprintf('echo "%s"\n', strrep(missing{k}, '"', '\"'))]; %#ok<AGROW>
    end
    body = [body 'echo PRESTUS_PROBE_OK'];
end

function env = make_env(tc, name, exe, body, executable)
% <tmp>/<name>/bin/<exe>: a shell script with the given body.
    if nargin < 5
        executable = true;
    end
    env = fullfile(tc.tmp, name);
    mkdir(fullfile(env, 'bin'));
    f = fullfile(env, 'bin', exe);
    fid = fopen(f, 'w');
    fprintf(fid, '#!/bin/sh\n%s\n', body);
    fclose(fid);
    if executable
        fileattrib(f, '+x');
    end
end
