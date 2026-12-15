function tf = hpc_cores_is_auto(parameters)
% HPC_CORES_IS_AUTO  True when hpc.cores is 'auto' (load-aware core count, HPC_AUTO_CORES)
%
% Use as:
%   tf = hpc_cores_is_auto(parameters)
%
% See also: HPC_AUTO_CORES, HPC_JOB_CORES

arguments
    parameters (1,1) struct
end

tf = isfield(parameters, 'hpc') && isfield(parameters.hpc, 'cores') && ...
    (ischar(parameters.hpc.cores) || isstring(parameters.hpc.cores)) && ...
    strcmpi(strtrim(char(parameters.hpc.cores)), 'auto');
end
