function candidates = tus_entry_rscript_candidates(env_path)
% TUS_ENTRY_RSCRIPT_CANDIDATES  Where Rscript sits in the TUS_entry conda environment
%
% The first existing file is the Rscript TUS_entry runs with. Shared by
% POSITION_TRANSDUCER_TUS_ENTRY (the run) and PRESTUS_CHECK_INSTALL (the report).
%
% Use as:
%   candidates = tus_entry_rscript_candidates(env_path)
%
% Input:
%   env_path - placement.tus_entry.env_path (the conda environment prefix)
%
% Output:
%   candidates - (1,:) cell of char paths, not checked for existence:
%                <env>/bin/Rscript, <env>/Scripts/Rscript.exe, <env>/Rscript
%
% See also: POSITION_TRANSDUCER_TUS_ENTRY, PRESTUS_CHECK_INSTALL

    arguments
        env_path {mustBeTextOrEmpty}
    end

    env_path = char(env_path);
    candidates = { ...
        fullfile(env_path, 'bin', 'Rscript'), ...
        fullfile(env_path, 'Scripts', 'Rscript.exe'), ...
        fullfile(env_path, 'Rscript') ...
    };
end

function mustBeTextOrEmpty(x)
% a path as char, a string scalar, or empty ([] from an empty YAML value counts as '')
    if ~(isempty(x) || ischar(x) || (isstring(x) && isscalar(x)))
        error('prestus:tusEntry:badPath', 'Expected a path as text, or empty.');
    end
end
