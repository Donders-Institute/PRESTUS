classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_prestus_version < matlab.unittest.TestCase
% TEST_PRESTUS_VERSION  The version label and the time-limited dirty check.
%
% Label: the version the code is or leads to. A tagged commit reads as its
% tag; a commit between tags as VERSION-<n>-g<hash>, so development after
% release v0.7.0 (VERSION v0.8.0-dev) never reads v0.7.0-<n>-g<hash>.
% Dirty check: on a network drive git status reads every tracked file and can
% take minutes; prestus_version waits at most 5 s and records dirty as
% 'unknown'. A fake git on PATH stands in for git (slow or quick status, any
% describe output) and a VERSION file in a temporary folder for the
% repository. No real repository is read.
%
% Run with:   results = runtests('tests/test_prestus_version.m');

    properties
        TmpDir = ''
        OldPath = ''
    end

    methods (TestMethodSetup)
        function setup(tc)
            if ispc
                tc.assumeFail('The fake git is a POSIX shell script.');
            end
            tc.TmpDir = tempname;
            mkdir(tc.TmpDir);
            tc.OldPath = getenv('PATH');
            setenv('PATH', [tc.TmpDir pathsep tc.OldPath]);
        end
    end

    methods (TestMethodTeardown)
        function cleanup(tc)
            setenv('PATH', tc.OldPath);
            if isfolder(tc.TmpDir)
                rmdir(tc.TmpDir, 's');
            end
        end
    end

    methods (Test)
        function slow_git_status_gives_unknown(tc)
            tc.fake_git('sleep 30');
            t0 = tic;
            [out, ~, ~, info] = evalc_version(tc.TmpDir);
            tc.verifyLessThan(toc(t0), 20, 'the dirty check waits about 5 s, not until git finishes');
            tc.verifyEqual(info.dirty, 'unknown');
            tc.verifyEqual(info.commit, 'abc1234', 'the quick git calls still report');
            tc.verifySubstring(out, 'longer than 5 s');
        end

        function quick_git_status_gives_clean(tc)
            tc.fake_git('true');
            [out, ~, ~, info] = evalc_version(tc.TmpDir);
            tc.verifyEqual(info.dirty, 'no');
            tc.verifyFalse(contains(out, 'longer than'));
        end

        function quick_git_status_with_changes_gives_dirty(tc)
            tc.fake_git('echo " M functions/x.m"');
            [~, ~, ~, info] = evalc_version(tc.TmpDir);
            tc.verifyEqual(info.dirty, 'yes');
        end

        function label_cases(tc)
            % {describe output, VERSION file ('' = none), expected label}
            cases = {
                'v0.7.0-0-gabc1234',      'v0.7.0',     'v0.7.0'                   % release tag
                'v0.7.0-rc1-0-gabc1234',  'v0.7.0-rc1', 'v0.7.0-rc1'               % rc tag
                'v0.7.0-rc1-5-gabc1234',  'v0.7.0-rc1', 'v0.7.0-rc1-5-gabc1234'    % after an rc
                'v0.7.0-15-gabc1234',     'v0.8.0-dev', 'v0.8.0-dev-15-gabc1234'   % development after a release
                'v0.6.1-212-gabc1234',    'v0.7.0-dev', 'v0.7.0-dev-212-gabc1234'  % before the first rc
                'v0.7.0-3-gabc1234',      'v0.7.0',     'v0.7.0-3-gabc1234'        % main after a release (patches)
                'abc1234',                'v0.7.0-dev', 'v0.7.0-dev-gabc1234'      % no tag reachable
                'v0.7.0-15-gabc1234',     '',           'v0.7.0-15-gabc1234'       % no VERSION file: git describe's
                };
            for i = 1:size(cases, 1)
                [describe_out, version_file, expected] = cases{i, :};
                tc.fake_git('true', describe_out);
                tc.write_version(version_file);
                [~, ~, ver, info] = evalc_version(tc.TmpDir);
                tc.verifyEqual(ver, expected, sprintf('describe %s, VERSION ''%s''', describe_out, version_file));
                tc.verifyEqual(info.version, expected);
                tc.verifyEqual(info.describe, describe_out, 'the raw describe is kept');
            end
        end

        function label_without_git_is_version_file(tc)
            tc.fake_git('true', '', true);       % every git call fails
            tc.write_version('v0.7.0-dev');
            [~, hash, ver, info] = evalc_version(tc.TmpDir);
            tc.verifyEqual(ver, 'v0.7.0-dev');
            tc.verifyEqual(hash, 'unknown');
            tc.verifyEqual(info.describe, '');
        end

        function label_without_git_or_version_file_is_unknown(tc)
            tc.fake_git('true', '', true);
            [~, ~, ver] = evalc_version(tc.TmpDir);
            tc.verifyEqual(ver, 'unknown');
        end
    end

    methods
        function fake_git(tc, status_cmd, describe_out, fail_all)
            % git <-C dir> [--no-optional-locks] <subcommand> ...: 'status' runs
            % status_cmd, 'describe' prints describe_out; the others answer at
            % once. fail_all: every call exits 128 (no repository).
            if nargin < 3, describe_out = 'v0.7.0-0-gabc1234'; end
            if nargin < 4, fail_all = false; end
            file = fullfile(tc.TmpDir, 'git');
            fid = fopen(file, 'w');
            fprintf(fid, '#!/bin/sh\n');
            if fail_all
                fprintf(fid, 'echo "fatal: not a git repository" >&2\nexit 128\n');
            else
                fprintf(fid, 'for a in "$@"; do\n  case "$a" in\n');
                fprintf(fid, '    status) %s; exit 0;;\n', status_cmd);
                fprintf(fid, '    rev-parse) echo abc1234; exit 0;;\n');
                fprintf(fid, '    branch) echo development; exit 0;;\n');
                fprintf(fid, '    log) echo 2026-12-09; exit 0;;\n');
                fprintf(fid, '    describe) echo %s; exit 0;;\n', describe_out);
                fprintf(fid, '  esac\ndone\nexit 1\n');
            end
            fclose(fid);
            fileattrib(file, '+x');
        end

        function write_version(tc, version_file)
            % VERSION in the fake repository root (TmpDir); '' removes it
            file = fullfile(tc.TmpDir, 'VERSION');
            if isfile(file), delete(file); end
            if ~isempty(version_file)
                fid = fopen(file, 'w');
                fprintf(fid, '%s\n', version_file);
                fclose(fid);
            end
        end
    end
end

function [out, hash, ver, info] = evalc_version(root)
    [out, hash, ver, info] = evalc('prestus_version(root)');
end
