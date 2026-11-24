classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_hpc_job_triage < matlab.unittest.TestCase
% TEST_HPC_JOB_TRIAGE  Job classification from scheduler state and SLURM logs.
%
% Every class of HPC_CLASSIFY_JOB, each from a log excerpt of a real failed PRESTUS job
% (time limit, oom-kill, MATLAB error with and without "Error using", Python traceback, CUDA),
% plus the scheduler-only states. Negative controls: a COMPLETED job whose log reports a caught
% error stays 'ok', and a log without a cause and without a state stays 'unknown'. HPC_JOB_TRIAGE
% is run on a folder of fake logs (flat and Recursive) without sacct.
%
% Run with:   results = runtests('tests/test_hpc_job_triage.m');

    properties (Constant)
        % {name, state, reason, log text, expected class, expected substring of detail/where}
        Cases = {
            'timeout',   '',              '', ...
                'slurmstepd: error: *** JOB 56451460 ON dccn-c067 CANCELLED AT 2026-11-18T02:44:18 DUE TO TIME LIMIT ***', ...
                'timeout', 'wall-time'
            'timeout_state', 'TIMEOUT',   '', '', 'timeout', 'wall-time'
            'oom',       '',              '', ...
                sprintf(['/var/spool/slurm/slurmd/job56446985/slurm_script: line 12: 2967050 Killed  matlab -batch "temp_matlab_x"\n' ...
                         'slurmstepd: error: Detected 1 oom-kill event(s) in StepId=56446985.batch.']), ...
                'out_of_memory', 'memory'
            'oom_state', 'OUT_OF_MEMORY', '', '', 'out_of_memory', 'memory'
            'matlab_using', 'FAILED',     '', ...
                sprintf(['{\bError using isppa_scale_factor\n' ...
                         'target_isppa_wcm2 = 29.94 W/cm², but no free-water baseline is recorded, so the\n\n' ...
                         'Error in apply_isppa_scaling (line 62)\n    [scale_p, baseline] = isppa_scale_factor(target, \n' ...
                         'Error in temp_matlab_20261117_192032_a73941e5 (line 5)\n}\b']), ...
                'matlab_error', 'apply_isppa_scaling (line 62)'
            'matlab_assert', 'FAILED',    '', ...
                sprintf(['PTRI-OFF steps must be integer\n\nError in round_if_integer (line 26)\n' ...
                         '    assert(abs(round(x) - x) < 1e-6, err_msg);\n\nError in thermal_parameters (line 99)\n']), ...
                'matlab_error', 'PTRI-OFF steps must be integer'
            'python',    'FAILED',        '', ...
                sprintf(['Traceback (most recent call last):\n  File "/x/run_jwave_sim.py", line 40, in <module>\n' ...
                         '  File "/x/time_varying.py", line 12, in ongrid_wave_prop_params\n' ...
                         'IndexError: list index out of range\n']), ...
                'python_error', 'IndexError'
            'gpu',       'FAILED',        '', ...
                sprintf('Error using gpuArray\nOut of memory on device. To view more detail about available memory on the GPU, use ''gpuDevice()''.\n'), ...
                'gpu_error', 'Out of memory on device'
            'dependency', 'PENDING', 'DependencyNeverSatisfied', '', 'dependency', 'never start'
            'pending',   'PENDING',       'Priority', '', 'pending', 'Priority'
            'running',   'RUNNING',       '', '', 'running', ''
            'node_fail', 'NODE_FAIL',     '', '', 'node_fail', 'node'
            'cancelled', 'CANCELLED by 1234', '', '', 'cancelled', 'CANCELLED by 1234'
            'failed',    'FAILED',        '', 'some output without a cause', 'failed', 'FAILED'
            'ok',        'COMPLETED',     '', 'simulation completed', 'ok', ''
            % negative controls
            'ok_caught', 'COMPLETED',     '', sprintf('Error using foo\nhandled and reported\n'), 'ok', 'caught'
            'unknown',   '',              '', 'nothing to see', 'unknown', ''
        }
    end

    methods (Test)
        function every_class(tc)
            C = tc.Cases;
            for k = 1:size(C, 1)
                r = hpc_classify_job(C{k, 2}, C{k, 3}, C{k, 4});
                tc.verifyEqual(r.class, C{k, 5}, C{k, 1});
                if ~isempty(C{k, 6})
                    tc.verifySubstring([r.detail ' ' r.where], C{k, 6}, C{k, 1});
                end
            end
        end

        function generated_script_frame_is_not_the_cause(tc)
            r = hpc_classify_job('FAILED', '', sprintf( ...
                'Error using niftiwrite>parseInputs\nThe input filename must be specified as a string\nError in temp_matlab_1 (line 5)\n'));
            tc.verifyEqual(r.where, '');
            tc.verifyEmpty(r.frames);
            tc.verifySubstring(r.detail, 'input filename');
        end

        function stack_is_innermost_first(tc)
            r = hpc_classify_job('FAILED', '', sprintf( ...
                'Error using a\nmsg\nError in b (line 2)\nError in c (line 3)\nError in temp_matlab_9 (line 1)\n'));
            tc.verifyEqual(r.frames, {'b (line 2)', 'c (line 3)'});
            tc.verifyEqual(r.where, 'b (line 2)');
        end

        function folder_without_scheduler(tc)
            root = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            hpc = fullfile(root, 'sub-001', 'log_hpc');
            mkdir(hpc);
            write(fullfile(hpc, 'sub-001_slurm_error_111.log'), ...
                'slurmstepd: error: *** JOB 111 ON n1 CANCELLED AT 2026-01-01T00:00:00 DUE TO TIME LIMIT ***');
            write(fullfile(hpc, 'sub-001_slurm_output_111.log'), 'progress ...');
            write(fullfile(hpc, 'sub-001_slurm_error_222.log'), sprintf('Error using x\nboom\nError in y (line 1)\n'));
            write(fullfile(hpc, 'sub-001_job111_report.txt'), 'not a job log');

            T = hpc_job_triage(hpc, Sacct=false, Quiet=true);
            tc.verifyEqual(sort(T.job_id)', {'111', '222'});
            tc.verifyEqual(T.class{strcmp(T.job_id, '111')}, 'timeout');
            tc.verifyEqual(T.class{strcmp(T.job_id, '222')}, 'matlab_error');
            tc.verifyEqual(T.job_name{strcmp(T.job_id, '222')}, 'sub-001');

            % from the study folder: only with Recursive
            tc.verifyEqual(height(hpc_job_triage(root, Sacct=false, Quiet=true)), 0);
            tc.verifyEqual(height(hpc_job_triage(root, Recursive=true, Sacct=false, Quiet=true)), 2);

            % job IDs with their log folder: only the requested ones
            T2 = hpc_job_triage(222, LogDir=hpc, Sacct=false, Quiet=true);
            tc.verifyEqual(T2.job_id, {'222'});
            tc.verifyEqual(T2.class, {'matlab_error'});

            % CSV output
            csv = fullfile(root, 'triage.csv');
            hpc_job_triage(hpc, Sacct=false, Quiet=true, CsvFile=csv);
            tc.verifyTrue(isfile(csv));
        end
    end
end

function write(f, txt)
    fid = fopen(f, 'w');
    fprintf(fid, '%s', txt);
    fclose(fid);
end
