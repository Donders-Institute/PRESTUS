function T = hpc_job_triage(target, options)
% HPC_JOB_TRIAGE  Classify the SLURM jobs of a run folder (or a list of job IDs) and say why each failed
%
% Finds the jobs, asks the scheduler for their state (sacct; squeue for jobs
% still queued) and reads each job's SLURM error and output logs, then
% classifies every job with HPC_CLASSIFY_JOB: ok, running, pending,
% dependency (will never start), timeout, out_of_memory, gpu_error,
% matlab_error (with the message and the innermost function and line),
% python_error, node_fail, cancelled, failed, unknown. Prints one line per
% job that needs attention and a count per class, and optionally writes the
% table to CSV.
%
% Jobs are found from the log file names PRESTUS writes
% (<subject>_slurm_error_<id>.log, <subject>_slurm_output_<id>.log) and from
% slurm-<id>.out. Without sacct (e.g. on a laptop reading a copied folder),
% the class comes from the logs alone.
%
% Use as:
%   T = hpc_job_triage(log_dir)                       % one log_hpc folder
%   T = hpc_job_triage(study_dir, Recursive=true)     % every log_hpc below
%   T = hpc_job_triage([56447388 56447390])           % job IDs (sacct only)
%   T = hpc_job_triage(ids, LogDir=log_dir)           % job IDs with their logs
%   T = hpc_job_triage(..., Since="2026-11-20", CsvFile="triage.csv", Sacct=false)
%
% Input:
%   target            - folder (char/string) or numeric vector of job IDs
%   options.Recursive - search every log_hpc folder below target (default false)
%   options.LogDir    - folder with the logs when target is job IDs (default '')
%   options.Since     - only logs modified on or after this date (datetime or
%                       text; default: all)
%   options.Sacct     - query the scheduler (default true; skipped when sacct
%                       is not on PATH)
%   options.CsvFile   - write the table here (default: none)
%   options.Quiet     - no console summary (default false)
%
% Output:
%   T - table, one row per job: job_id, job_name, class, detail, where,
%       state, exit_code, elapsed_s, max_rss_gb, req_mem_gb, timelimit, log_dir
%
% Example (DCCN, in a SLURM job or interactive MATLAB on a compute node):
%   T = hpc_job_triage('/project/2425122.01/PRESTUS_dev/data/tussim/<study>', Recursive=true);
%   T(~ismember(T.class, {'ok', 'running', 'pending'}), :)
%
% See also: HPC_CLASSIFY_JOB, HPC_JOB_REPORT, HPC_SUBMIT_JOB

    arguments
        target
        options.Recursive (1,1) logical = false
        options.LogDir = ''
        options.Since = []
        options.Sacct (1,1) logical = true
        options.CsvFile = ''
        options.Quiet (1,1) logical = false
    end

    % ---- jobs and their log files ----
    logs = containers.Map('KeyType', 'char', 'ValueType', 'any');   % id -> {files}
    dirs = containers.Map('KeyType', 'char', 'ValueType', 'char');  % id -> folder
    if isnumeric(target)
        ids = arrayfun(@(x) sprintf('%.0f', x), target(:)', 'UniformOutput', false);
        if ~isempty(options.LogDir)
            [logs, dirs] = collect_logs(char(options.LogDir), false, options.Since, logs, dirs);
            % keep only the requested jobs
            for k = keys(logs)
                if ~ismember(k{1}, ids), remove(logs, k{1}); remove(dirs, k{1}); end
            end
        end
    else
        folder = char(string(target));
        if ~isfolder(folder)
            error('prestus:triage:noFolder', 'Folder not found: %s', folder);
        end
        [logs, dirs] = collect_logs(folder, options.Recursive, options.Since, logs, dirs);
        ids = keys(logs);
    end
    ids = unique(ids);
    if isempty(ids)
        T = empty_table();
        if ~options.Quiet
            fprintf('[triage] no SLURM job logs found.\n');
        end
        return
    end

    % ---- scheduler ----
    acct = struct();
    if options.Sacct && on_path('sacct')
        acct = query_sacct(ids);
        acct = query_squeue(ids, acct);
    end

    % ---- classify ----
    n = numel(ids);
    rows = cell(n, 12);
    for i = 1:n
        id = ids{i};
        a = get_acct(acct, id);
        txt = '';
        if isKey(logs, id)
            txt = read_files(logs(id));
        end
        r = hpc_classify_job(a.state, a.reason, txt);
        d = '';
        if isKey(dirs, id), d = dirs(id); end
        name = a.name;
        if isempty(name) && isKey(logs, id)
            job_logs = logs(id);
            [~, f] = fileparts(job_logs{1});
            name = regexprep(f, '_slurm_(error|output)_\d+$', '');
        end
        rows(i, :) = {id, name, r.class, r.detail, r.where, a.state, a.exit_code, ...
            a.elapsed_s, a.max_rss_gb, a.req_mem_gb, a.timelimit, d};
    end
    T = cell2table(rows, 'VariableNames', {'job_id', 'job_name', 'class', 'detail', 'where', ...
        'state', 'exit_code', 'elapsed_s', 'max_rss_gb', 'req_mem_gb', 'timelimit', 'log_dir'});

    if ~isempty(options.CsvFile)
        writetable(T, char(options.CsvFile));
    end
    if ~options.Quiet
        print_summary(T);
    end
end

% =========================================================================
function [logs, dirs] = collect_logs(folder, recursive, since, logs, dirs)
    if recursive
        files = [dir(fullfile(folder, '**', 'log_hpc', '*.log')); ...
                 dir(fullfile(folder, '**', 'log_hpc', '*.out'))];
        if endsWith(folder, 'log_hpc')
            files = [files; dir(fullfile(folder, '*.log')); dir(fullfile(folder, '*.out'))];
        end
    else
        files = [dir(fullfile(folder, '*.log')); dir(fullfile(folder, '*.out'))];
    end
    if ~isempty(since) && ~isempty(files)
        t0 = datetime(since);
        files = files(datetime([files.datenum], 'ConvertFrom', 'datenum') >= t0);
    end
    for k = 1:numel(files)
        tok = regexp(files(k).name, '(?:_slurm_(?:error|output)_|^slurm-)(\d+)\.(?:log|out)$', ...
            'tokens', 'once');
        if isempty(tok)
            continue
        end
        id = tok{1};
        f = fullfile(files(k).folder, files(k).name);
        if isKey(logs, id)
            logs(id) = [logs(id), {f}];
        else
            logs(id) = {f};
            dirs(id) = files(k).folder;
        end
    end
end

function txt = read_files(files)
    txt = '';
    for k = 1:numel(files)
        try
            txt = [txt, newline, fileread(files{k})]; %#ok<AGROW>
        catch
            % an unreadable log only costs its text
        end
    end
end

% -------------------------------------------------------------------------
function acct = query_sacct(ids)
% One sacct call for all jobs; MaxRSS is the maximum over the job's steps.
    acct = struct();
    [status, out] = run_command({'sacct', '-j', strjoin(ids, ','), '--noheader', '--parsable2', ...
        '--format=JobID,JobName%80,State,ExitCode,ElapsedRaw,ReqMem,Timelimit,MaxRSS'});
    if status ~= 0
        return
    end
    lines = strsplit(strtrim(out), newline);
    for k = 1:numel(lines)
        p = strsplit(strtrim(lines{k}), '|');
        if numel(p) < 8, continue; end
        jid = strtok(p{1}, '.');           % 123.batch -> 123
        jid = regexprep(jid, '_\d+$', ''); % array task suffix
        key = ['j' jid];
        a = get_acct(acct, jid);
        if ~contains(p{1}, '.')            % the allocation line
            a.name = p{2};
            a.state = p{3};
            a.exit_code = p{4};
            a.elapsed_s = str2double(p{5});
            a.req_mem_gb = parse_mem_gb(p{6});
            a.timelimit = p{7};
        end
        a.max_rss_gb = max([a.max_rss_gb, parse_mem_gb(p{8})], [], 'omitnan');
        acct.(key) = a;
    end
end

function acct = query_squeue(ids, acct)
% Reason for jobs still pending (sacct does not report it on all versions).
    [status, out] = run_command({'squeue', '-h', '-j', strjoin(ids, ','), '-o', '%i|%T|%r'});
    if status ~= 0
        return
    end
    lines = strsplit(strtrim(out), newline);
    for k = 1:numel(lines)
        p = strsplit(strtrim(lines{k}), '|');
        if numel(p) < 3, continue; end
        a = get_acct(acct, p{1});
        a.state = p{2};
        a.reason = p{3};
        acct.(['j' p{1}]) = a;
    end
end

function a = get_acct(acct, id)
    key = ['j' id];
    if isfield(acct, key)
        a = acct.(key);
    else
        a = struct('name', '', 'state', '', 'reason', '', 'exit_code', '', ...
            'elapsed_s', NaN, 'max_rss_gb', NaN, 'req_mem_gb', NaN, 'timelimit', '');
    end
end

function gb = parse_mem_gb(s)
% sacct memory ('64G', '64Gn', '12345678K', '1.5T', '') to GB.
    gb = NaN;
    tok = regexp(strtrim(s), '^([\d.]+)([KMGTP]?)[nc]?$', 'tokens', 'once');
    if isempty(tok), return; end
    v = str2double(tok{1});
    switch tok{2}
        case 'K', gb = v / 1024^2;
        case 'M', gb = v / 1024;
        case 'G', gb = v;
        case 'T', gb = v * 1024;
        case 'P', gb = v * 1024^2;
        otherwise, gb = v / 1024^3;
    end
end

function tf = on_path(name)
    tf = false;
    d = strsplit(getenv('PATH'), pathsep);
    for k = 1:numel(d)
        if ~isempty(d{k}) && isfile(fullfile(d{k}, name))
            tf = true;
            return
        end
    end
end

% -------------------------------------------------------------------------
function print_summary(T)
    quiet = {'ok', 'running', 'pending'};
    bad = T(~ismember(T.class, quiet), :);
    fprintf('\n[triage] %d job(s)\n', height(T));
    for i = 1:height(bad)
        mem = '';
        if strcmp(bad.class{i}, 'out_of_memory') && ~isnan(bad.req_mem_gb(i))
            mem = sprintf(' (peak %.1f of %.0f GB)', bad.max_rss_gb(i), bad.req_mem_gb(i));
        elseif strcmp(bad.class{i}, 'timeout') && ~isempty(bad.timelimit{i})
            mem = sprintf(' (limit %s)', bad.timelimit{i});
        end
        where = '';
        if ~isempty(bad.where{i}), where = [' @ ' bad.where{i}]; end
        fprintf('  %-10s %-14s %s%s%s  [%s]\n', bad.job_id{i}, bad.class{i}, ...
            bad.detail{i}, mem, where, bad.job_name{i});
    end
    [cls, ~, g] = unique(T.class);
    counts = accumarray(g, 1);
    parts = arrayfun(@(k) sprintf('%s %d', cls{k}, counts(k)), 1:numel(cls), 'UniformOutput', false);
    fprintf('  by class: %s\n\n', strjoin(parts, ', '));
end

function T = empty_table()
    T = cell2table(cell(0, 12), 'VariableNames', {'job_id', 'job_name', 'class', 'detail', ...
        'where', 'state', 'exit_code', 'elapsed_s', 'max_rss_gb', 'req_mem_gb', 'timelimit', 'log_dir'});
end
