classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_hpc_auto_cores < matlab.unittest.TestCase
% TEST_HPC_AUTO_CORES  Unit tests for hpc.cores 'auto' (hpc_auto_cores_decide, hpc_auto_cores)
%
% The decision rule on fixed queue states: every condition (node cores, node
% memory, own pending jobs, per-user caps with the half-cap rule above the
% default, partition wall-time limit), the tie rule, both wall-time sources
% (prediction with buffer and floor; timelimit raised, never lowered), and the
% fallback. Both CPU solvers' fits. On a SLURM node, hpc_queue_state and the
% whole resolution are also run against the live cluster (skipped elsewhere).
%
%   Run with:   results = runtests('tests/test_hpc_auto_cores.m');

    properties (TestParameter)
        fit = struct('cpp_cpu', [5.047 92.98], 'matlab_cpu', [39.173 343.777]);
    end

    methods (Static)
        function s = state(idle, mem_gb, varargin)
            % nodes from vectors; options: pending, used_cpu, used_mem, cap_cpu, cap_mem, max_time
            o = struct('pending', zeros(0, 2), 'used_cpu', 0, 'used_mem', 0, ...
                'cap_cpu', 300, 'cap_mem', 2560, 'max_time', 3 * 86400);
            for k = 1:2:numel(varargin), o.(varargin{k}) = varargin{k + 1}; end
            s.nodes = struct('idle_cores', num2cell(idle), 'free_mem_gb', num2cell(mem_gb));
            s.pending = o.pending;
            s.caps = struct('name', 'normal', 'cpu', o.cap_cpu, 'mem_gb', o.cap_mem, ...
                'used_cpu', o.used_cpu, 'used_mem_gb', o.used_mem);
            s.max_time_s = o.max_time;
        end

        function r = req(fit, varargin)
            r = struct('candidates', [1 2 4 8 16], 'default', 8, 'mem_gb', 20, 'fit', fit, ...
                'timelimit_s', 4 * 3600, 'predicted_s', [], 'buffer', 1.5, 'floor_s', 1800, 'tie', 0.10);
            for k = 1:2:numel(varargin), r.(varargin{k}) = varargin{k + 1}; end
        end
    end

    methods (Test)

        function quiet_cluster_takes_16(tc, fit)
            d = hpc_auto_cores_decide(tc.state([32 32], [400 400]), tc.req(fit));
            tc.verifyEqual(d.cores, 16);
            tc.verifyTrue(d.starts_now);
            tc.verifyEqual(d.timelimit_s, 4 * 3600);          % fewer than default: never lowered
        end

        function node_cores_limit_the_choice(tc, fit)
            d = hpc_auto_cores_decide(tc.state([4 2], [400 400]), tc.req(fit));
            tc.verifyEqual(d.cores, 4);
            tc.verifyGreaterThan(d.timelimit_s, 4 * 3600);     % fewer cores: wall time raised
            tc.verifyEqual(mod(d.timelimit_s, 60), 0);
        end

        function node_memory_counts(tc, fit)
            % 32 idle cores but 10 GB unallocated: a 20 GB job does not fit -> fallback
            d = hpc_auto_cores_decide(tc.state(32, 10), tc.req(fit));
            tc.verifyEqual(d.cores, 8);
            tc.verifyFalse(d.starts_now);
            tc.verifySubstring(d.reason, 'memory');
        end

        function own_pending_jobs_take_their_place_first(tc, fit)
            % node 1 (16 idle) goes to the user's pending 16-core job; node 2 has 8
            s = tc.state([16 8], [400 400], 'pending', [16 20]);
            d = hpc_auto_cores_decide(s, tc.req(fit));
            tc.verifyEqual(d.cores, 8);
            % a batch submitted one by one: each job sees the previous ones pending
            s = tc.state([32 32], [400 400]);
            got = zeros(1, 6);
            for j = 1:6
                d = hpc_auto_cores_decide(s, tc.req(fit));
                got(j) = d.cores;
                if d.starts_now, s.pending(end+1, :) = [d.cores 20]; end
                s.caps.used_cpu = s.caps.used_cpu + d.cores;
            end
            tc.verifyEqual(got(1:4), [16 16 16 16]);           % 64 idle cores: four 16-core jobs
            tc.verifyEqual(got(5:6), [8 8]);                   % then nothing fits: fallback, queued
        end

        function half_cap_above_default(tc, fit)
            % 140 of 300 in use: 16 would pass half the cap (150), 8 stays within the cap
            d = hpc_auto_cores_decide(tc.state(32, 400, 'used_cpu', 140), tc.req(fit));
            tc.verifyEqual(d.cores, 8);
            tc.verifyTrue(d.starts_now);
        end

        function full_cap_at_or_below_default(tc, fit)
            d = hpc_auto_cores_decide(tc.state(32, 400, 'used_cpu', 296), tc.req(fit));
            tc.verifyEqual(d.cores, 4);
            d = hpc_auto_cores_decide(tc.state(32, 400, 'used_cpu', 300), tc.req(fit));
            tc.verifyEqual(d.cores, 8);
            tc.verifyFalse(d.starts_now);
            tc.verifySubstring(d.reason, 'cap');
            d = hpc_auto_cores_decide(tc.state(32, 400, 'used_mem', 2550), tc.req(fit));
            tc.verifyFalse(d.starts_now);                      % memory cap counts too
        end

        function no_cap_is_inf(tc, fit)
            d = hpc_auto_cores_decide(tc.state(32, 400, 'cap_cpu', Inf, 'cap_mem', Inf, 'used_cpu', 1e4), tc.req(fit));
            tc.verifyEqual(d.cores, 16);
        end

        function prediction_sets_wall_time(tc, fit)
            pred = [40000 21000 11000 6000 4000];              % on 1 2 4 8 16 cores
            d = hpc_auto_cores_decide(tc.state(32, 400), tc.req(fit, 'predicted_s', pred));
            tc.verifyEqual(d.cores, 16);
            tc.verifyEqual(d.timelimit_s, 1.5 * 4000);
            d = hpc_auto_cores_decide(tc.state(32, 400), tc.req(fit, 'predicted_s', pred / 10));
            tc.verifyEqual(d.timelimit_s, 1800);               % floor
        end

        function partition_limit_drops_candidates(tc, fit)
            % only 2 cores free; raised wall time of 2 cores > 4 h partition limit
            d = hpc_auto_cores_decide(tc.state(2, 400, 'max_time', 4 * 3600), tc.req(fit));
            tc.verifyEqual(d.cores, 8);
            tc.verifyFalse(d.starts_now);
            tc.verifyEqual(d.timelimit_s, 4 * 3600);
        end

        function tie_prefers_fewer_cores(tc)
            % nearly serial work: every count within 10 % of the fastest -> 1 core
            d = hpc_auto_cores_decide(tc.state(32, 400), tc.req([100 10]));
            tc.verifyEqual(d.cores, 1);
        end

        function table_lists_every_candidate(tc, fit)
            d = hpc_auto_cores_decide(tc.state(32, 400), tc.req(fit));
            tc.verifyEqual(sort(d.table.cores)', [1 2 4 8 16]);
            tc.verifyEqual(d.table.rel_time(d.table.cores == 8), 1, 'AbsTol', 1e-12);
        end

        function gpu_solver_gets_cluster_default(tc)
            p = struct('hpc', struct('cores', 'auto'), 'simulation', struct('code_type', 'cpp_gpu'));
            p = hpc_auto_cores(p);
            tc.verifyEmpty(p.hpc.cores);
            tc.verifyEqual(p.hpc.auto_cores_note, 'auto:not_cpu_solver');
        end

        function not_auto_is_untouched(tc)
            p = struct('hpc', struct('cores', 4, 'timelimit', '01:00:00'), 'simulation', struct('code_type', 'cpp_cpu'));
            tc.verifyEqual(hpc_auto_cores(p), p);
        end

        function resolves_to_a_number_anywhere(tc)
            % SLURM node: decided from the live cluster; elsewhere: the fallback (8)
            p = struct('hpc', struct('cores', 'auto', 'partition', '', 'memorylimit', 4, ...
                'timelimit', '01:00:00', 'auto_predicted_s', []), 'simulation', struct('code_type', 'cpp_cpu'));
            p = hpc_auto_cores(p);
            tc.verifyTrue(ismember(p.hpc.cores, [1 2 4 8 16]));
            tc.verifyGreaterThan(hpc_walltime_seconds(p.hpc.timelimit), 0);
            tc.verifyTrue(startsWith(p.hpc.auto_cores_note, 'auto:'));
        end

        function live_queue_state(tc)
            [status, ~] = system('command -v sinfo');
            tc.assumeEqual(status, 0, 'No SLURM here.');
            s = hpc_queue_state('');
            tc.verifyNotEmpty(s.nodes);
            tc.verifyTrue(all([s.nodes.idle_cores] >= 0));
            tc.verifyGreaterThan(s.max_time_s, 0);
            tc.verifyNotEmpty(s.caps);
            tc.verifySize(s.pending, [size(s.pending, 1) 2]);
        end

        function walltime_parser(tc)
            tc.verifyEqual(hpc_walltime_seconds('04:00:00'), 14400);
            tc.verifyEqual(hpc_walltime_seconds('3-00:00:00'), 259200);
            tc.verifyEqual(hpc_walltime_seconds('30'), 1800);
            tc.verifyEqual(hpc_walltime_seconds('infinite'), Inf);
            tc.verifyError(@() hpc_walltime_seconds('soon'), 'hpc_submit_job:badTimelimit');
        end

    end
end
