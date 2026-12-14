classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_hpc_job_cores < matlab.unittest.TestCase
% TEST_HPC_JOB_CORES  Unit tests for functions/hpc/hpc_job_cores
%
% Every solver with hpc.cores empty and set, plus a config without
% simulation.code_type. The Python mirror (workload.model_cores) is tested in
% nexus/tests/test_workload.py with the same cases.
%
%   Run with:   results = runtests('tests/test_hpc_job_cores.m');

    properties (TestParameter)
        cpu_solver = {'cpp_cpu', 'matlab_cpu'};
        gpu_solver = {'cpp_gpu', 'matlab_gpu'};
        any_solver = {'cpp_cpu', 'matlab_cpu', 'cpp_gpu', 'matlab_gpu'};
    end

    methods (Test)

        function cpu_solver_empty_gets_8(tc, cpu_solver)
            p = struct('hpc', struct('cores', []), 'simulation', struct('code_type', cpu_solver));
            tc.verifyEqual(hpc_job_cores(p), 8);
        end

        function gpu_solver_empty_keeps_cluster_default(tc, gpu_solver)
            p = struct('hpc', struct('cores', []), 'simulation', struct('code_type', gpu_solver));
            tc.verifyEmpty(hpc_job_cores(p));
        end

        function set_value_always_wins(tc, any_solver)
            for n = [1 4 16]
                p = struct('hpc', struct('cores', n), 'simulation', struct('code_type', any_solver));
                tc.verifyEqual(hpc_job_cores(p), n);
            end
        end

        function string_code_type(tc)
            p = struct('hpc', struct('cores', []), 'simulation', struct('code_type', "cpp_cpu"));
            tc.verifyEqual(hpc_job_cores(p), 8);
        end

        function unresolved_auto_follows_fixed_rule(tc, any_solver)
            % 'auto' left unresolved (qsub, direct call): as if hpc.cores were empty
            p = struct('hpc', struct('cores', 'auto'), 'simulation', struct('code_type', any_solver));
            q = struct('hpc', struct('cores', []), 'simulation', struct('code_type', any_solver));
            tc.verifyEqual(hpc_job_cores(p), hpc_job_cores(q));
            tc.verifyTrue(hpc_cores_is_auto(p));
            tc.verifyTrue(hpc_cores_is_auto(struct('hpc', struct('cores', " AUTO"))));
            tc.verifyFalse(hpc_cores_is_auto(q));
        end

        function missing_fields_keep_cluster_default(tc)
            tc.verifyEmpty(hpc_job_cores(struct('hpc', struct())));
            tc.verifyEmpty(hpc_job_cores(struct()));
        end

    end
end
