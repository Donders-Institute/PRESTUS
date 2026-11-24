function r = hpc_classify_job(state, reason, log_text)
% HPC_CLASSIFY_JOB  Classify one scheduler job from its state and log text
%
% Turns what a person reads in sacct/squeue and the job's SLURM logs into one
% class and a one-line cause. The scheduler state wins where it is specific
% (time limit, memory, node failure, dependency); otherwise the log text
% decides. Used by HPC_JOB_TRIAGE; pure (no scheduler or file access).
%
% Classes:
%   ok                 COMPLETED with exit code 0
%   running, pending   still in the queue
%   dependency         PENDING with reason DependencyNeverSatisfied: a job it
%                      waits for failed, so it will never start
%   timeout            TIMEOUT, or "CANCELLED ... DUE TO TIME LIMIT" in the log
%   out_of_memory      OUT_OF_MEMORY, or an oom-kill line in the log
%   gpu_error          CUDA / GPU memory error in the log
%   matlab_error       a MATLAB error ("Error using" / "Error in" frames)
%   python_error       a Python traceback
%   node_fail          NODE_FAIL
%   cancelled          CANCELLED for another reason (by the user, a dependency)
%   failed             FAILED without a recognised cause in the log
%   unknown            no state and nothing recognised in the log
%
% Use as:
%   r = hpc_classify_job(state, reason, log_text)
%
% Input:
%   state    - scheduler state (sacct State or squeue %T), '' if unknown;
%              e.g. 'COMPLETED', 'FAILED', 'TIMEOUT', 'CANCELLED by 123'
%   reason   - squeue reason for pending jobs (e.g. 'DependencyNeverSatisfied'), or ''
%   log_text - concatenated SLURM error and output logs, '' if none
%
% Output:
%   r - struct with fields
%         .class    - class name (above)
%         .detail   - one-line cause (error message, limit, reason)
%         .where    - innermost MATLAB frame 'function (line N)', or the
%                     Python 'file:line', '' if none
%         .frames   - MATLAB stack, innermost first ('fn (line N)' cellstr)
%
% See also: HPC_JOB_TRIAGE, HPC_JOB_REPORT

    arguments
        state  = ''
        reason = ''
        log_text = ''
    end
    state  = strtrim(char(string(state)));
    reason = strtrim(char(string(reason)));
    txt    = clean_text(char(string(log_text)));

    r = struct('class', 'unknown', 'detail', '', 'where', '', 'frames', {{}});
    [msg, frames] = matlab_error(txt);
    r.frames = frames;
    if ~isempty(frames)
        r.where = frames{1};
    end
    base = upper(strtok(state));   % 'CANCELLED by 123' -> 'CANCELLED'

    % ---- queue states ----
    if any(strcmp(base, {'PENDING', 'PD'}))
        if contains(reason, 'DependencyNeverSatisfied')
            r.class  = 'dependency';
            r.detail = 'waits on a job that failed (DependencyNeverSatisfied); it will never start';
        else
            r.class  = 'pending';
            r.detail = reason;
        end
        return
    end
    if any(strcmp(base, {'RUNNING', 'R', 'COMPLETING', 'CG', 'CONFIGURING', 'CF'}))
        r.class = 'running';
        return
    end
    % COMPLETED means exit code 0: error text in its log was caught and
    % reported (e.g. a child process killed while the job went on).
    if strcmp(base, 'COMPLETED')
        r.class = 'ok';
        if ~isempty(msg)
            r.detail = ['exit 0; the log reports a caught error: ' shorten(msg)];
        end
        return
    end

    % ---- scheduler-specific end states ----
    tl = regexp(txt, 'CANCELLED AT \S+ DUE TO TIME LIMIT', 'match', 'once');
    if strcmp(base, 'TIMEOUT') || ~isempty(tl)
        r.class  = 'timeout';
        r.detail = 'hit the wall-time limit (hpc.timelimit)';
        return
    end
    % Case-sensitive: SLURM's wording, not a GPU 'Out of memory on device'
    oom = regexp(txt, '[^\n]*(oom-kill|oom_kill|Out Of Memory)[^\n]*', 'match', 'once');
    if strcmp(base, 'OUT_OF_MEMORY') || ~isempty(oom)
        r.class  = 'out_of_memory';
        r.detail = 'killed by the memory limit (hpc.memorylimit)';
        return
    end
    if strcmp(base, 'NODE_FAIL')
        r.class  = 'node_fail';
        r.detail = 'the compute node failed; resubmit';
        return
    end

    % ---- causes in the log ----
    gpu =regexp(txt, '[^\n]*(CUDA error|CUDA_ERROR\w*|cudaError\w*|Out of memory on device|GPU[^\n]*out of memory)[^\n]*', ...
        'match', 'once', 'ignorecase');
    if ~isempty(gpu)
        r.class  = 'gpu_error';
        r.detail = shorten(gpu);
        return
    end
    if ~isempty(msg) || ~isempty(frames)
        r.class  = 'matlab_error';
        r.detail = shorten(msg);
        return
    end
    [py_msg, py_where] = python_error(txt);
    if ~isempty(py_msg)
        r.class  = 'python_error';
        r.detail = shorten(py_msg);
        r.where  = py_where;
        return
    end

    % ---- remaining states ----
    switch base
        case 'CANCELLED'
            r.class  = 'cancelled';
            r.detail = state;
        case {'FAILED', 'BOOT_FAIL', 'DEADLINE', 'PREEMPTED', 'REVOKED'}
            r.class  = 'failed';
            r.detail = sprintf('%s; no MATLAB or Python error in the log', state);
            killed = regexp(txt, '[^\n]*\<Killed\>[^\n]*', 'match', 'once');
            if ~isempty(killed)
                r.detail = shorten(killed);
            end
    end
end

% -------------------------------------------------------------------------
function txt = clean_text(txt)
% MATLAB -batch writes errors as '{<backspace>Error using ...}<backspace>'.
    txt = strrep(txt, char(8), '');
    txt = strrep(txt, sprintf('\r'), '');
end

function [msg, frames] = matlab_error(txt)
% First MATLAB error message and the stack below it (innermost first).
    msg = '';
    frames = {};
    tok = regexp(txt, 'Error using [^\n]*\n\s*([^\n]+)', 'tokens', 'once');
    if ~isempty(tok)
        msg = strtrim(tok{1});
        start = regexp(txt, 'Error using \S+', 'once');
    else
        start = regexp(txt, 'Error in \S+ \(line \d+\)', 'once');
        if ~isempty(start)
            % Script-level error: the message is the last non-empty line before
            % the first frame.
            before = strtrim(strsplit(txt(1:start-1), newline));
            before = before(~cellfun(@isempty, before));
            if ~isempty(before)
                msg = regexprep(before{end}, '^[{}\s]+', '');
            end
        end
    end
    if isempty(start)
        return
    end
    fr = regexp(txt(start:end), 'Error in (\S+) \(line (\d+)\)', 'tokens');
    frames = cellfun(@(t) sprintf('%s (line %s)', t{1}, t{2}), fr, 'UniformOutput', false);
    % The generated job script (temp_matlab_*, command_*) is not a cause.
    keep = ~startsWith(cellfun(@(t) t{1}, fr, 'UniformOutput', false), {'temp_matlab_', 'command_'});
    frames = frames(keep);
    if isempty(msg) && ~isempty(regexp(txt, 'Error using', 'once'))
        msg = 'MATLAB error';
    end
end

function [msg, where] = python_error(txt)
% Last exception line and innermost frame of the last Python traceback.
    msg = '';
    where = '';
    k = strfind(txt, 'Traceback (most recent call last)');
    if isempty(k)
        return
    end
    tail = txt(k(end):end);
    fr = regexp(tail, 'File "([^"]+)", line (\d+)', 'tokens');
    if ~isempty(fr)
        [~, f, e] = fileparts(fr{end}{1});
        where = sprintf('%s%s:%s', f, e, fr{end}{2});
    end
    % (MATLAB regexp has no \b word boundary: \b is a backspace)
    ex = regexp(tail, '^([A-Za-z_][\w.]*(Error|Exception|Interrupt)(:[^\n]*)?)$', 'tokens', 'lineanchors');
    if ~isempty(ex)
        msg = strtrim(ex{end}{1});
    else
        msg = 'Python traceback';
    end
end

function s = shorten(s)
    s = strtrim(regexprep(char(s), '\s+', ' '));
    if numel(s) > 160
        s = [s(1:157) '...'];
    end
end
