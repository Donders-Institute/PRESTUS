function s = hpc_walltime_seconds(t)
% HPC_WALLTIME_SECONDS  SLURM wall time text -> seconds
%
% Use as:
%   s = hpc_walltime_seconds('04:00:00')    % 14400
%   s = hpc_walltime_seconds('3-00:00:00')  % 259200
%
% Input:
%   t - '[D-]HH:MM:SS', also 'MM:SS' or plain minutes, as SLURM accepts;
%       'infinite' / 'UNLIMITED' give Inf
%
% Output:
%   s - seconds
%
% See also: HPC_SUBMIT_JOB, HPC_QUEUE_STATE, HPC_AUTO_CORES

arguments
    t (1,1) string   % char, string, or a number of minutes
end

t = strtrim(char(string(t)));
if any(strcmpi(t, {'infinite', 'unlimited'}))
    s = Inf;
    return
end
days = 0;
tok = regexp(t, '^(\d+)-(.*)$', 'tokens', 'once');
if ~isempty(tok)
    days = str2double(tok{1});
    t = tok{2};
end
parts = str2double(strsplit(t, ':'));
if any(isnan(parts)) || numel(parts) > 3
    error('hpc_submit_job:badTimelimit', 'Cannot parse wall time "%s" (expected HH:MM:SS).', t);
end
switch numel(parts)
    case 1, s = parts * 60;
    case 2, s = parts(1) * 60 + parts(2);
    case 3, s = parts(1) * 3600 + parts(2) * 60 + parts(3);
end
s = s + days * 86400;
end
