classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_install_check < matlab.unittest.TestCase
% TEST_INSTALL_CHECK  Installation report and Nexus Python discovery.
%
% Covers PRESTUS_CHECK_INSTALL (report fields, required parts of this
% checkout), CONDA_ENV_DIRS and FIND_NEXUS_PYTHON (an unusable
% $PRESTUS_NEXUS_PYTHON is tried and skipped). No data, no Nexus needed.
%
%   results = runtests('tests/test_install_check.m');

    methods (Test)

        function test_report_fields(tc)
            c = prestus_check_install(Quiet=true, Nexus=false);
            tc.verifyNotEmpty(c);
            tc.verifyEqual(sort(fieldnames(c))', ...
                sort({'name', 'required', 'ok', 'detail', 'fix', 'submodule', 'config'}));
            tc.verifyTrue(all(cellfun(@isempty, {c([c.ok]).fix})), ...
                'a check that passed has no fix');
        end

        function test_required_parts_of_this_checkout(tc)
            % the test run itself needs PRESTUS on the path and k-Wave
            c = prestus_check_install(Quiet=true, Nexus=false);
            names = {c.name};
            tc.verifyTrue(c(strcmp(names, 'PRESTUS on path')).ok);
            tc.verifyTrue(c(strcmp(names, 'k-Wave')).ok);
            tc.verifyTrue(all(cellfun(@isempty, {c.submodule})));
        end

        function test_conda_env_dirs_exist(tc)
            d = conda_env_dirs();
            tc.verifyClass(d, 'cell');
            tc.verifyTrue(all(cellfun(@isfolder, d)));
        end

        function test_unusable_python_is_skipped(tc)
            old = getenv('PRESTUS_NEXUS_PYTHON');
            tc.addTeardown(@() setenv('PRESTUS_NEXUS_PYTHON', old));
            setenv('PRESTUS_NEXUS_PYTHON', 'prestus-no-such-python');
            [python, tried] = find_nexus_python();
            tc.verifyNotEqual(python, 'prestus-no-such-python');
            tc.verifyEqual(tried(1).python, 'prestus-no-such-python');
            tc.verifyFalse(tried(1).ok);
        end

        function test_submodule_fetched_without_git_submodule(tc)
            % prestus_setup's fallback: an empty submodule folder is filled at
            % the commit the superproject pins (not the upstream's latest),
            % with git's built-in commands only; a path that is not a
            % submodule is reported, not fetched
            tc.assumeEqual(run_command({'git', '--version'}), 0, 'git not found');
            work = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            up = fullfile(work, 'upstream');
            super = fullfile(work, 'super');
            mkdir(up); mkdir(super);
            g = @(varargin) git_ok(tc, varargin{:});
            id = {'-c', 'user.name=t', '-c', 'user.email=t@example.org'};

            g('-C', up, 'init', '-q');
            write_text(fullfile(up, 'a.txt'), 'pinned');
            g('-C', up, 'add', 'a.txt');
            g('-C', up, id{:}, 'commit', '-q', '-m', 'pinned');
            pinned = strtrim(g('-C', up, 'rev-parse', 'HEAD'));
            write_text(fullfile(up, 'a.txt'), 'later');
            g('-C', up, id{:}, 'commit', '-q', '-am', 'later');

            g('-C', super, 'init', '-q');
            g('-C', super, 'config', '-f', '.gitmodules', 'submodule.external/sub.path', 'external/sub');
            g('-C', super, 'config', '-f', '.gitmodules', 'submodule.external/sub.url', up);
            g('-C', super, 'add', '.gitmodules');
            g('-C', super, 'update-index', '--add', '--cacheinfo', ['160000,' pinned ',external/sub']);
            g('-C', super, id{:}, 'commit', '-q', '-m', 'superproject');
            mkdir(fullfile(super, 'external', 'sub'));

            ok = fetch_submodules_direct(super, {'external/sub'});
            tc.verifyTrue(ok);
            tc.verifyEqual(strtrim(fileread(fullfile(super, 'external', 'sub', 'a.txt'))), 'pinned');
            tc.verifyEqual(strtrim(g('-C', super, 'config', 'submodule.external/sub.url')), up);

            ok = tc.verifyWarning(@() fetch_submodules_direct(super, {'external/none'}), ...
                'prestus:submodules');
            tc.verifyFalse(ok);
        end
    end
end

function out = git_ok(tc, varargin)
    [status, out] = run_command([{'git'}, varargin]);
    tc.assertEqual(status, 0, sprintf('git %s: %s', strjoin(varargin, ' '), out));
end

function write_text(f, txt)
    fid = fopen(f, 'w');
    fprintf(fid, '%s\n', txt);
    fclose(fid);
end
