function [S, info] = source_dense_signal(W_src, all_cw, precision, varargin)
% SOURCE_DENSE_SIGNAL  Dense per-point source signals, built in blocks of time steps
%
% Returns cast(W_src * double(all_cw), precision) without holding the
% double-precision product of the whole matrix: each block of time steps is
% multiplied in double and cast into a preallocated array of the simulation
% precision. Peak memory is the result plus one block, instead of the
% result plus a double copy of it (three times the result in single).
% Each output column depends only on the same column of all_cw, so the
% values equal those of the one-shot expression.
%
% Before allocating, the size of the result is compared with the memory
% left in the job's cgroup (SLURM); a result that cannot fit stops the run
% with the numbers and the alternatives.
%
% Use as:
%   S = source_dense_signal(W_src, all_cw, 'single')
%
% Input:
%   W_src     - (num_src, n_elem) sparse double, grid weight of each element at each source point
%   all_cw    - (n_elem, Nt) single or double, drive signal of each element
%   precision - (1,:) char, 'single' or 'double'
%   Name-value:
%     'BlockBytes' - scalar, size of the double block product [bytes] (default 1e9)
%     'HeadroomGB' - scalar, free memory to check against [GB]; default: cgroup
%                    limit minus current use (log_memory_usage); NaN skips the check
%
% Output:
%   S    - (num_src, Nt) array of class precision
%   info - struct: .need_gb (size of S), .headroom_gb (free memory checked against, NaN if unknown)

ip = inputParser;
ip.addParameter('BlockBytes', 1e9, @(x) isnumeric(x) && isscalar(x) && x > 0);
ip.addParameter('HeadroomGB', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x)));
ip.parse(varargin{:});
opt = ip.Results;

num_src = size(W_src, 1);
Nt      = size(all_cw, 2);
bytes   = 4 * (1 + strcmp(precision, 'double'));
need_gb = num_src * Nt * bytes / 1e9;

headroom_gb = opt.HeadroomGB;
if isempty(headroom_gb)
    mem = log_memory_usage('before dense source signal');
    headroom_gb = (mem.cg_limit_gb - mem.cg_current_gb) * 1024^3 / 1e9;   % GiB -> GB
end
fprintf('[source_create] dense source signal: %d points x %d steps (%s) = %.1f GB; free memory %.1f GB\n', ...
    num_src, Nt, precision, need_gb, headroom_gb);
if isfinite(headroom_gb) && need_gb > headroom_gb
    error('PRESTUS:sourceMemory', ...
        ['The source signal needs %.1f GB (%d source points x %d time steps, %s) but the job has %.1f GB free.\n' ...
         'Request more memory, use simulation.code_type matlab_gpu or matlab_cpu (they compute the ' ...
         'signal on the fly and need no such matrix), or reduce the number of time steps or source points.'], ...
        need_gb, num_src, Nt, precision, headroom_gb);
end

info = struct('need_gb', need_gb, 'headroom_gb', headroom_gb);
S   = zeros(num_src, Nt, precision);
blk = max(1, floor(opt.BlockBytes / (8 * max(num_src, 1))));
for c0 = 1:blk:Nt
    c = c0:min(c0 + blk - 1, Nt);
    % full(): with one element and a one-step block the product stays sparse,
    % which cast cannot convert to single; full() does not change the values.
    S(:, c) = cast(full(W_src * double(all_cw(:, c))), precision);
end
end
