function parameters = hpc_auto_cores(parameters)
% HPC_AUTO_CORES  Resolve hpc.cores 'auto' to a core count and wall time before a SLURM submission
%
% Opt-in (hpc.cores: 'auto'); design: local/hpc_auto-cores_design.md. For a CPU
% solver (cpp_cpu, matlab_cpu), reads the partition's load and the user's limits
% now (HPC_QUEUE_STATE) and takes the fastest core count of 16, 8, 4, 2, 1 that
% can start now (HPC_AUTO_CORES_DECIDE); none: 8, queued as with the fixed
% rule. The wall time follows the choice: buffer x the Nexus' predicted job time
% (hpc.auto_predicted_s) when given, else hpc.timelimit raised for fewer cores
% than 8. Other solvers get the cluster default (1 core); any failure (query,
% load model) falls back to the fixed rule (HPC_JOB_CORES) with one line of
% explanation, so 'auto' never blocks a submission.
%
% Each call decides one job. The user's pending jobs count as placed on the
% nodes and against the caps, so the jobs of a batch, submitted one after
% another, spread over the free nodes and fall back to fewer cores as the
% cluster fills.
%
% Use as:
%   parameters = hpc_auto_cores(parameters)
%
% Input:
%   parameters - PRESTUS config struct; relevant fields:
%                  .hpc.cores ('auto'), .hpc.partition, .hpc.memorylimit [GB],
%                  .hpc.timelimit, .hpc.auto_predicted_s (seconds on 1, 2, 4,
%                  8, 16 cores, or []), .hpc.auto_walltime_buffer,
%                  .hpc.auto_walltime_floor, .simulation.code_type
%
% Output:
%   parameters - .hpc.cores a number ([] for a non-CPU solver), .hpc.timelimit
%                set from the decision, .hpc.auto_cores_note (one line, exported
%                to the job as PRESTUS_AUTO_CORES and kept in run_stats.jsonl)
%
% See also: HPC_AUTO_CORES_DECIDE, HPC_QUEUE_STATE, HPC_JOB_CORES, HPC_SUBMIT_JOB

arguments
    parameters (1,1) struct
end

if ~hpc_cores_is_auto(parameters)
    return
end
CANDIDATES = [1 2 4 8 16];                 % order of hpc.auto_predicted_s
code_type = '';
if isfield(parameters, 'simulation') && isfield(parameters.simulation, 'code_type')
    code_type = char(parameters.simulation.code_type);
end
parameters.hpc.cores = [];                 % fixed rule unless decided below
fixed = hpc_job_cores(parameters);
if ~any(strcmp(code_type, {'cpp_cpu', 'matlab_cpu'}))
    parameters.hpc.auto_cores_note = 'auto:not_cpu_solver';
    fprintf('hpc.cores auto: %s is not a CPU solver; cluster default cores.\n', code_type);
    return
end

try
    partition = '';
    if isfield(parameters.hpc, 'partition'), partition = char(parameters.hpc.partition); end
    state = hpc_queue_state(partition);
    req = struct();
    req.candidates  = CANDIDATES;
    req.default     = fixed;
    req.mem_gb      = parameters.hpc.memorylimit;
    req.fit         = cpu_thread_fit(code_type);
    req.timelimit_s = hpc_walltime_seconds(parameters.hpc.timelimit);
    req.predicted_s = field_or(parameters.hpc, 'auto_predicted_s', []);
    if iscell(req.predicted_s), req.predicted_s = cell2mat(req.predicted_s); end
    req.predicted_s = double(req.predicted_s(:)');
    req.buffer      = field_or(parameters.hpc, 'auto_walltime_buffer', 1.5);
    req.floor_s     = hpc_walltime_seconds(field_or(parameters.hpc, 'auto_walltime_floor', '00:30:00'));
    req.tie         = 0.10;
    d = hpc_auto_cores_decide(state, req);
catch ME
    parameters.hpc.cores = fixed;
    parameters.hpc.auto_cores_note = sprintf('auto:fallback=%d', fixed);
    fprintf('hpc.cores auto: cannot decide (%s); %d cores (fixed rule).\n', ME.message, fixed);
    return
end

parameters.hpc.cores = d.cores;
parameters.hpc.timelimit = format_walltime(d.timelimit_s);
parameters.hpc.auto_cores_note = sprintf('auto:cores=%d,now=%d,wall=%s,partition=%s', ...
    d.cores, d.starts_now, parameters.hpc.timelimit, state.partition);
fprintf('hpc.cores auto (%s): %s; wall time %s.\n', state.partition, d.reason, parameters.hpc.timelimit);
for k = 1:numel(state.caps)
    c = state.caps(k);
    fprintf('  per-user cap %s: %g of %g cores, %.0f of %g GB in use (running + pending for resources)\n', ...
        c.name, c.used_cpu, c.cpu, c.used_mem_gb, c.mem_gb);
end
t = d.table;
for k = 1:height(t)
    fprintf('  %2d cores: node %s, caps %s, time %s, relative run time %.2f, wall %s\n', t.cores(k), ...
        yn(t.fits_node(k)), yn(t.within_caps(k)), yn(t.fits_time(k)), t.rel_time(k), format_walltime(t.walltime_s(k)));
end
end

function fit = cpu_thread_fit(code_type)
% [ns_serial ns_parallel] of the load model's CPU thread fit (nexus/prestus_nexus/throughput.yaml)
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
y = yaml.loadFile(fullfile(root, 'nexus', 'prestus_nexus', 'throughput.yaml'));
entries = y.acoustic;
if isstruct(entries), entries = num2cell(entries); end
for k = 1:numel(entries)
    e = entries{k};
    if isfield(e, 'ns_parallel') && isfield(e, 'code_type') && strcmp(e.code_type, code_type)
        fit = [double(e.ns_serial), double(e.ns_parallel)];
        return
    end
end
error('hpc_auto_cores:noFit', 'No CPU thread fit for %s in throughput.yaml.', code_type);
end

function v = field_or(s, name, default)
v = default;
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); end
end

function t = format_walltime(s)
s = ceil(s);
d = floor(s / 86400); s = s - d * 86400;
t = sprintf('%d-%02d:%02d:%02d', d, floor(s / 3600), floor(mod(s, 3600) / 60), mod(s, 60));
end

function c = yn(tf)
if tf, c = 'yes'; else, c = 'no'; end
end
