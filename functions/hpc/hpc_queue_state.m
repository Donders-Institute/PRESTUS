function state = hpc_queue_state(partition)
% HPC_QUEUE_STATE  SLURM partition load and the user's limits, for hpc.cores 'auto'
%
% Reads, at this moment: idle cores and unallocated memory per usable node of
% the partition (sinfo), the partition's wall-time limit (sinfo), the per-user
% caps of the user's default QoS and the partition QoS (sacctmgr, scontrol),
% and the cores and memory of the user's running jobs and of the pending jobs
% that wait only for resources or priority (squeue); jobs held by a dependency
% or another limit (e.g. GPU jobs at the per-user GPU cap) are not counted.
% Errors when a query fails; HPC_AUTO_CORES then falls back to the fixed rule.
% sbatch --test-only is not used: on the DCCN cluster (Slurm 22.05) its start
% times were wrong in both directions (local/hpc_auto-cores_design.md).
%
% Use as:
%   state = hpc_queue_state(partition)
%
% Input:
%   partition - partition name; '' = the cluster's default partition
%
% Output:
%   state - struct as HPC_AUTO_CORES_DECIDE reads it (.nodes, .pending, .caps,
%           .max_time_s), plus .partition, .qos (the QoS names read), .user
%
% See also: HPC_AUTO_CORES, HPC_AUTO_CORES_DECIDE

arguments
    partition {mustBeTextScalar} = ''
end

user = getenv('USER');
assert(~isempty(user), 'hpc_queue_state:noUser', 'USER is not set.');
partition = char(strtrim(partition));
if isempty(partition)
    parts = query({'sinfo', '-h', '-o', '%P'});
    def = parts(endsWith(parts, '*'));
    assert(~isempty(def), 'hpc_queue_state:noDefault', 'No default partition in sinfo.');
    partition = erase(def{1}, '*');
end
state = struct('partition', partition, 'user', user);

% nodes: idle cores (CPUsState A/I/O/T) and unallocated memory (Memory - AllocMem, MB)
rows = query({'sinfo', '-p', partition, '-N', '-h', '-O', ...
    'NodeHost:80,CPUsState:30,Memory:20,AllocMem:20,StateCompact:30'});
nodes = struct('name', {}, 'idle_cores', {}, 'free_mem_gb', {});
for k = 1:numel(rows)
    f = strsplit(strtrim(rows{k}));
    if numel(f) < 5, continue, end
    st = lower(f{5});
    if ~any(strcmp(st, {'idle', 'mix', 'mixed'})), continue, end   % drain, down, resv, ... (and * = not responding)
    cs = str2double(strsplit(f{2}, '/'));
    m = str2double(f{3}) - str2double(f{4});
    if numel(cs) ~= 4 || any(isnan(cs)) || isnan(m), continue, end
    nodes(end+1) = struct('name', f{1}, 'idle_cores', cs(2), 'free_mem_gb', m / 1024); %#ok<AGROW>
end
assert(~isempty(nodes), 'hpc_queue_state:noNodes', 'No usable node in partition %s.', partition);
[~, ia] = unique({nodes.name}, 'stable');
state.nodes = nodes(ia);

% partition wall-time limit
lim = query({'sinfo', '-p', partition, '-h', '-o', '%l'});
state.max_time_s = slurm_time_s(lim{1});

% QoS: the user's default QoS (else 'normal', SLURM's default) and the partition QoS
q = query({'sacctmgr', '-n', '-P', 'show', 'assoc', ['user=' user], 'format=defaultqos'});
q = q(~cellfun(@isempty, strtrim(q)));
job_qos = 'normal';
if ~isempty(q), job_qos = strtrim(q{1}); end
pq = regexp(strjoin(query({'scontrol', 'show', 'partition', partition, '-o'}), ' '), 'QoS=(\S+)', 'tokens', 'once');
part_qos = '';
if ~isempty(pq) && ~strcmpi(pq{1}, 'N/A'), part_qos = pq{1}; end
names = unique([{job_qos}, {part_qos}], 'stable');
names = names(~cellfun(@isempty, names));
state.qos = names;

% the user's jobs: state | cores | memory | partitions | QoS | reason
jobs = query({'squeue', '-u', user, '-h', '-o', '%T|%C|%m|%P|%q|%r'});
J = struct('state', {}, 'cpu', {}, 'mem_gb', {}, 'part', {}, 'qos', {}, 'reason', {});
for k = 1:numel(jobs)
    f = strsplit(jobs{k}, '|');
    if numel(f) < 6, continue, end
    if ~any(strcmp(f{1}, {'RUNNING', 'PENDING', 'CONFIGURING'})), continue, end
    J(end+1) = struct('state', f{1}, 'cpu', str2double(f{2}), 'mem_gb', mem_gb(f{3}), ...
        'part', {strsplit(f{4}, ',')}, 'qos', f{5}, 'reason', f{6}); %#ok<AGROW>
end
% pending jobs that can start once resources free up (not those waiting on a
% dependency, a hold, or a limit such as QOSMaxGRESPerUser)
competing = arrayfun(@(j) strcmp(j.state, 'PENDING') && ...
    any(strcmp(j.reason, {'Priority', 'Resources', 'None'})), J);
pend = zeros(0, 2);
for k = find(competing & arrayfun(@(j) any(strcmp(j.part, partition)), J))
    pend(end+1, :) = [J(k).cpu, J(k).mem_gb]; %#ok<AGROW>
end
state.pending = pend;
% jobs that count against the per-user caps: running ones (as SLURM counts them)
% plus the competing pending ones, so a batch submitted one by one sees its own jobs
counted = competing | ~strcmp({J.state}, 'PENDING');

% per-user caps (MaxTRESPerUser) and what the user's jobs use of them
caps = struct('name', {}, 'cpu', {}, 'mem_gb', {}, 'used_cpu', {}, 'used_mem_gb', {});
for k = 1:numel(names)
    r = query({'sacctmgr', '-n', '-P', 'show', 'qos', names{k}, 'format=name,maxtrespu'});
    tres = '';
    if ~isempty(r)
        f = strsplit(r{1}, '|');
        if numel(f) >= 2, tres = f{2}; end
    end
    cpu = tres_value(tres, 'cpu');
    mem = tres_value(tres, 'mem') / 1024;                      % MB -> GB
    if strcmp(names{k}, part_qos)
        in = arrayfun(@(j) any(strcmp(j.part, partition)), J);  % partition QoS: jobs in this partition
    else
        in = strcmp({J.qos}, names{k});                         % job QoS: jobs under it
    end
    in = in & counted;
    caps(end+1) = struct('name', names{k}, 'cpu', cpu, 'mem_gb', mem, ...
        'used_cpu', sum([J(in).cpu]), 'used_mem_gb', sum([J(in).mem_gb])); %#ok<AGROW>
end
state.caps = caps;
end

function lines = query(argv)
[status, out] = run_command(argv, 'Timeout', 30);
if status ~= 0
    error('hpc_queue_state:query', '%s failed (%d): %s', strjoin(argv, ' '), status, strtrim(out));
end
lines = strsplit(strtrim(out), newline);
lines = lines(~cellfun(@isempty, strtrim(lines)));
end

function v = tres_value(tres, key)
% 'cpu=300,mem=2.50T' -> 300 (cpu) or MB (mem); Inf when absent
tok = regexp(tres, ['(?:^|,)' key '=([\d.]+)([KMGTP]?)'], 'tokens', 'once');
if isempty(tok)
    v = Inf;
    return
end
v = str2double(tok{1});
if strcmp(key, 'mem')
    v = v * unit_mb(tok{2});
end
end

function g = mem_gb(s)
% squeue %m ('20G', '2000M', '4Gc' per CPU is read as per job) -> GB
tok = regexp(s, '^([\d.]+)([KMGTP]?)', 'tokens', 'once');
if isempty(tok), g = 0; return, end
g = str2double(tok{1}) * unit_mb(tok{2}) / 1024;
end

function f = unit_mb(u)
switch u
    case 'K', f = 1 / 1024;
    case {'', 'M'}, f = 1;
    case 'G', f = 1024;
    case 'T', f = 1024^2;
    case 'P', f = 1024^3;
end
end

function s = slurm_time_s(t)
% '3-00:00:00', '72:00:00', 'infinite' -> seconds (n/a = no limit)
if strcmpi(strtrim(t), 'n/a')
    s = Inf;
else
    s = hpc_walltime_seconds(t);
end
end
