classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_prestus_version < matlab.unittest.TestCase
% TEST_PRESTUS_VERSION  The dirty check of prestus_version is time-limited.
%
% On a network drive git status reads every tracked file and can take
% minutes; prestus_version waits at most 5 s and records dirty as 'unknown'.
% A fake git on PATH stands in for a slow (sleeping) and a quick git status
% (negative control). No real repository is read.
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
    end

    methods
        function fake_git(tc, status_cmd)
            % git <-C dir> [--no-optional-locks] <subcommand> ...: 'status' runs
            % status_cmd; the others answer at once
            file = fullfile(tc.TmpDir, 'git');
            fid = fopen(file, 'w');
            fprintf(fid, '#!/bin/sh\n');
            fprintf(fid, 'for a in "$@"; do\n  case "$a" in\n');
            fprintf(fid, '    status) %s; exit 0;;\n', status_cmd);
            fprintf(fid, '    rev-parse) echo abc1234; exit 0;;\n');
            fprintf(fid, '    branch) echo development; exit 0;;\n');
            fprintf(fid, '    log) echo 2026-12-09; exit 0;;\n');
            fprintf(fid, '    describe) echo v0.7.0; exit 0;;\n');
            fprintf(fid, '  esac\ndone\nexit 1\n');
            fclose(fid);
            fileattrib(file, '+x');
        end
    end
end

function [out, hash, ver, info] = evalc_version(root)
    [out, hash, ver, info] = evalc('prestus_version(root)');
end
