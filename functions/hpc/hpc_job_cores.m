function cores = hpc_job_cores(parameters)
% HPC_JOB_CORES  CPU cores to request for a PRESTUS cluster job
%
% Returns hpc.cores when it is set. When it is empty, a job with a CPU solver
% (simulation.code_type 'cpp_cpu' or 'matlab_cpu') gets 8 cores: the k-Wave CPU
% builds and MATLAB run one thread per allocated core (acoustic_simulation.m
% reads SLURM_CPUS_PER_TASK), and on the cluster nodes 8 cores give about
% 65-75 % of the 16-core speed for half the cores. Any other job returns [],
% which leaves the count to the cluster (1 CPU on the DCCN cluster, where a GPU
% job gets DefCpuPerGPU=1).
%
% Use as:
%   cores = hpc_job_cores(parameters)
%
% Input:
%   parameters - PRESTUS config struct; relevant fields:
%                  .hpc.cores             - requested cores ([] = default above;
%                                           'auto' = load-aware, HPC_AUTO_CORES)
%                  .simulation.code_type  - solver
%
% Output:
%   cores - positive integer, or [] for the cluster default
%
% See also: HPC_SUBMIT_JOB, HPC_AUTO_CORES, ACOUSTIC_SIMULATION

arguments
    parameters (1,1) struct
end

CPU_SOLVER_CORES = 8;   % keep equal to CPU_SOLVER_CORES in nexus/prestus_nexus/workload.py

cores = [];
% 'auto' is resolved before submission (HPC_AUTO_CORES); unresolved, e.g. under
% qsub or when a script calls this directly, it follows the fixed rule below
if isfield(parameters, 'hpc') && isfield(parameters.hpc, 'cores') && ~isempty(parameters.hpc.cores) && ...
        ~hpc_cores_is_auto(parameters)
    cores = parameters.hpc.cores;
    return
end
if isfield(parameters, 'simulation') && isfield(parameters.simulation, 'code_type') && ...
        any(strcmp(char(parameters.simulation.code_type), {'cpp_cpu', 'matlab_cpu'}))
    cores = CPU_SOLVER_CORES;
end
end
