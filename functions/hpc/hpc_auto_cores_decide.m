function d = hpc_auto_cores_decide(state, req)
% HPC_AUTO_CORES_DECIDE  Core count and wall time for hpc.cores 'auto' (decision rule only)
%
% Picks the fastest candidate core count that can start now on the cluster as
% the queue state describes it; no scheduler calls, so tests can feed fixed
% states. HPC_AUTO_CORES gathers the state (HPC_QUEUE_STATE) and applies the
% result; design: local/hpc_auto-cores_design.md.
%
% A candidate can start now when
%   - a node fits it: idle cores >= candidate and unallocated memory >= the
%     request, after the user's own pending jobs (state.pending) are placed on
%     the nodes first, so jobs submitted one after another spread out instead
%     of all counting on the same free node;
%   - the per-user caps allow it: for every cap, cores and memory in use (running
%     and pending jobs) plus the candidate stay within the cap; above the
%     default core count, within half the cap, so auto mode never takes more
%     than half of the user's allowance beyond what the fixed default would;
%   - its wall time fits the partition's maximum.
% Run time of c cores, relative: serial + parallel / c (req.fit, from the load
% model's CPU thread fit). Among the candidates that start now the fastest wins;
% a smaller count within req.tie (fraction) of the fastest time is preferred. If
% none starts now: req.default cores, which SLURM queues as before.
%
% Wall time per candidate: with req.predicted_s (the Nexus' predicted job time
% on req.candidates cores, upper end of its range), max(floor, buffer x
% predicted); else the user's timelimit, raised by the run-time ratio for fewer
% cores than the default (never lowered).
%
% Use as:
%   d = hpc_auto_cores_decide(state, req)
%
% Input:
%   state - struct:
%     .nodes      - struct array, .idle_cores, .free_mem_gb (unallocated memory)
%     .pending    - Nx2 [cores mem_gb] of the user's pending jobs that can start
%                   on this partition (placed first-fit before the candidates)
%     .caps       - struct array, .name, .cpu, .mem_gb (Inf = no cap),
%                   .used_cpu, .used_mem_gb (the user's running + pending jobs)
%     .max_time_s - partition wall-time limit [s] (Inf = none)
%   req - struct:
%     .candidates  - core counts to try, e.g. [16 8 4 2 1]
%     .default     - fallback core count (8)
%     .mem_gb      - memory per job [GB]
%     .fit         - [serial parallel] of the CPU thread fit (any unit)
%     .timelimit_s - user's hpc.timelimit [s]
%     .predicted_s - [] or predicted job seconds, one per candidate
%     .buffer      - factor on predicted_s (1.5)
%     .floor_s     - minimum wall time [s] (1800)
%     .tie         - fraction (0.10)
%
% Output:
%   d - struct: .cores, .timelimit_s, .starts_now (logical), .reason (char),
%       .table (one row per candidate: cores, fits_node, within_caps,
%       fits_time, rel_time, walltime_s)
%
% See also: HPC_AUTO_CORES, HPC_QUEUE_STATE, HPC_JOB_CORES

arguments
    state (1,1) struct
    req (1,1) struct
end

cand = sort(req.candidates(:)', 'descend');
nc = numel(cand);
rel = req.fit(1) + req.fit(2) ./ cand;                 % relative run time
rel_default = req.fit(1) + req.fit(2) / req.default;

% wall time per candidate
wall = zeros(1, nc);
for i = 1:nc
    wall(i) = walltime_for(cand(i), req, rel(i) / rel_default);
end
fits_time = wall <= state.max_time_s;

% free capacity after the user's own pending jobs are placed first-fit
idle = [state.nodes.idle_cores];
mem  = [state.nodes.free_mem_gb];
pend = state.pending;
for k = 1:size(pend, 1)
    j = find(idle >= pend(k, 1) & mem >= pend(k, 2), 1);
    if ~isempty(j)
        idle(j) = idle(j) - pend(k, 1);
        mem(j)  = mem(j)  - pend(k, 2);
    end
end
fits_node = arrayfun(@(c) any(idle >= c & mem >= req.mem_gb), cand);

% per-user caps (half of each cap for counts above the default)
within = true(1, nc);
for i = 1:nc
    share = 1;
    if cand(i) > req.default, share = 0.5; end
    for k = 1:numel(state.caps)
        cp = state.caps(k);
        if cp.used_cpu + cand(i) > share * cp.cpu || cp.used_mem_gb + req.mem_gb > share * cp.mem_gb
            within(i) = false;
        end
    end
end

ok = fits_node & within & fits_time;
d = struct();
d.table = table(cand', fits_node', within', fits_time', rel' / rel_default, wall', ...
    'VariableNames', {'cores', 'fits_node', 'within_caps', 'fits_time', 'rel_time', 'walltime_s'});
if any(ok)
    best = min(rel(ok));
    pick = min(cand(ok & rel <= (1 + req.tie) * best));
    d.cores = pick;
    d.starts_now = true;
    d.reason = sprintf('%d cores start now (fastest that fits: %d)', pick, max(cand(ok)));
else
    d.cores = req.default;
    d.starts_now = false;
    why = {};
    if ~any(fits_node), why{end+1} = 'no node has the cores and memory free'; end
    if ~any(within),    why{end+1} = 'per-user cap reached'; end
    if ~any(fits_time), why{end+1} = 'wall time above the partition limit'; end
    if isempty(why),    why{end+1} = 'no candidate meets all conditions'; end
    d.reason = sprintf('none starts now (%s): %d cores, queued', strjoin(why, '; '), req.default);
end
d.timelimit_s = min(walltime_for(d.cores, req, (req.fit(1) + req.fit(2) / d.cores) / rel_default), ...
    max(state.max_time_s, req.timelimit_s));
end

function s = walltime_for(c, req, ratio)
% wall time [s] of c cores; ratio = run time of c cores / of the default count
i = find(req.candidates == c, 1);
if ~isempty(req.predicted_s) && ~isempty(i) && i <= numel(req.predicted_s) && ...
        isfinite(req.predicted_s(i)) && req.predicted_s(i) > 0
    s = max(req.floor_s, req.buffer * req.predicted_s(i));
else
    s = req.timelimit_s * max(1, ratio);
end
s = ceil(s / 60) * 60;                                  % whole minutes
end
