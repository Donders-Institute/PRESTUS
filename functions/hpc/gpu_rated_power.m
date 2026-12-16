function [watts, label] = gpu_rated_power(gpu_name, default_w)
% GPU_RATED_POWER  Rated board power of a GPU, for the CO2e estimate
%
% Looks the GPU up in the bandwidth table of nexus/prestus_nexus/throughput.yaml
% (field watts: rated board power from NVIDIA specifications; a MIG slice gets
% its share of the card). The Nexus CO2 prediction (prestus_nexus/carbon.py)
% reads the same table, so the prediction and HPC_JOB_REPORT agree.
%
% Names from any source match: a SLURM gres type ('nvidia_a100-pcie-40gb'), a
% gpuDevice name ('NVIDIA A100-PCIE-40GB'), or hpc.gpu. Names are compared in
% lower case with spaces and underscores as hyphens and without the 'nvidia-'
% and 'tesla-' prefixes; the entry whose longest match key occurs in the name
% wins, so a MIG slice beats its full card.
%
% Usage:
%   [watts, label] = gpu_rated_power(gpu_name)
%   [watts, label] = gpu_rated_power(gpu_name, default_w)
%
% Inputs:
%   gpu_name  - GPU name (char or string); '' when unknown
%   default_w - power when no entry matches or the table is unreadable (default 300)
%
% Outputs:
%   watts - rated power [W]
%   label - where the value comes from, e.g. 'A100 PCIe 40GB, 250 W rated'
%
% See also: HPC_JOB_REPORT

arguments
    gpu_name = ''
    default_w (1,1) double = 300
end

watts = default_w;
label = sprintf('GPU not identified, %g W assumed', default_w);
name = normalise_gpu_name(gpu_name);
if strlength(strip(name, '-')) == 0
    return
end

entries = bandwidth_table();
best = 0;
for i = 1:numel(entries)
    e = entries{i};
    if ~isstruct(e) || ~isfield(e, 'watts') || ~isfield(e, 'match') || ~isnumeric(e.watts) || isempty(e.watts)
        continue
    end
    keys = string(e.match);
    for k = 1:numel(keys)
        key = normalise_gpu_name(keys(k));
        if strlength(key) > best && contains(name, key)
            best = strlength(key);
            watts = double(e.watts);
            if isfield(e, 'name'), nm = string(e.name); else, nm = keys(1); end
            label = sprintf('%s, %g W rated', nm, watts);
        end
    end
end
if best == 0
    label = sprintf('%s not in the GPU table, %g W assumed', strtrim(char(gpu_name)), default_w);
end
end

% --------------------------------------------------------------------------
function n = normalise_gpu_name(s)
n = lower(string(s));
if isempty(n) || ismissing(n), n = ""; return, end
n = regexprep(n, '[\s_]+', '-');
n = replace(n, ["nvidia-", "tesla-"], "");
end

% --------------------------------------------------------------------------
function entries = bandwidth_table()
% The bandwidth list of throughput.yaml as a cell of structs, read once per session.
persistent cache
if ~isempty(cache)
    entries = cache;
    return
end
entries = {};
f = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'nexus', 'prestus_nexus', 'throughput.yaml');
try
    t = yaml.loadFile(f);
    if isfield(t, 'bandwidth')
        b = t.bandwidth;
        if isstruct(b), b = num2cell(b); end
        entries = b;
    end
catch
    % An unreadable table falls back to default_w; the label says so.
end
cache = entries;
end
