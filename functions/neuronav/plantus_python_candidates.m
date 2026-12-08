function candidates = plantus_python_candidates(env_path, simnibs_bin)
% PLANTUS_PYTHON_CANDIDATES  Python interpreters PlanTUS may run in, in order of preference
%
% The first existing file is the interpreter PlanTUS runs in. Shared by
% POSITION_TRANSDUCER_PLANTUS (the run) and PRESTUS_CHECK_INSTALL (the report).
%
%   env_path set (placement.plantus.env_path):
%     1. <env_path>/simnibs_env/bin/python          (SimNIBS installer, macOS/Linux)
%     2. <env_path>/simnibs_env/Scripts/python.exe  (SimNIBS installer, Windows)
%     3. <env_path>/python, <env_path>/python.exe   (an environment's bin/ folder)
%     4. <env_path>/bin/python                      (an environment's root folder)
%   env_path empty: the interpreter that charm in simnibs_bin runs
%   (SIMNIBS_INSTALL_INFO); {''} when simnibs_bin is empty too.
%
% Use as:
%   candidates = plantus_python_candidates(env_path, simnibs_bin)
%
% Input:
%   env_path    - placement.plantus.env_path ('' = use the SimNIBS install)
%   simnibs_bin - startup.simnibs_bin_path ('' if unset)
%
% Output:
%   candidates - (1,:) cell of char paths, not checked for existence
%
% See also: POSITION_TRANSDUCER_PLANTUS, SIMNIBS_INSTALL_INFO, PRESTUS_CHECK_INSTALL

    arguments
        env_path    {mustBeTextOrEmpty}
        simnibs_bin {mustBeTextOrEmpty}
    end

    env_path = char(env_path);
    simnibs_bin = char(simnibs_bin);
    if isempty(env_path)
        candidates = {''};
        if ~isempty(simnibs_bin)
            info = simnibs_install_info(simnibs_bin);
            candidates = {info.python};
        end
    else
        candidates = { ...
            fullfile(env_path, 'simnibs_env', 'bin',     'python'), ...
            fullfile(env_path, 'simnibs_env', 'Scripts', 'python.exe'), ...
            fullfile(env_path, 'python'), ...
            fullfile(env_path, 'python.exe'), ...
            fullfile(env_path, 'bin', 'python') ...
        };
    end
end

function mustBeTextOrEmpty(x)
% a path as char, a string scalar, or empty ([] from an empty YAML value counts as '')
    if ~(isempty(x) || ischar(x) || (isstring(x) && isscalar(x)))
        error('prestus:plantus:badPath', 'Expected a path as text, or empty.');
    end
end
