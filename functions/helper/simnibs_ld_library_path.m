function ld = simnibs_ld_library_path(parameters)
% SIMNIBS_LD_LIBRARY_PATH  LD_LIBRARY_PATH prefix for SimNIBS tools (charm, mni2subject, ...)
%
% hpc.ld_library_path when set, followed by the libraries of the SimNIBS install
% in startup.simnibs_bin_path (<simnibs package>/external/lib/linux, the folder
% SimNIBS puts on its own search path), so the library path follows the selected
% SimNIBS environment. The install's folder stays when hpc.ld_library_path is
% set: without it, MATLAB's library folders (later in LD_LIBRARY_PATH) supply a
% libgmp without __gmpq_add, and SimNIBS' CGAL extension fails to import.
% '' when neither exists (e.g. on macOS or Windows).
%
% Use as:
%   ld = simnibs_ld_library_path(parameters)
%
% Input:
%   parameters - PRESTUS config (hpc.ld_library_path, startup.simnibs_bin_path)
%
% Output:
%   ld - folder to prepend to LD_LIBRARY_PATH, or ''
%
% See also: SIMNIBS_INSTALL_INFO, SEGMENTATION_RUN, CONVERT_FINAL_TO_MNI_SIMNIBS

    parts = {};
    if isfield(parameters, 'hpc') && isfield(parameters.hpc, 'ld_library_path') ...
            && ~isempty(parameters.hpc.ld_library_path)
        parts{end+1} = char(parameters.hpc.ld_library_path);
    end
    if ~ispc && isfield(parameters, 'startup') && isfield(parameters.startup, 'simnibs_bin_path') ...
            && ~isempty(parameters.startup.simnibs_bin_path)
        info = simnibs_install_info(char(parameters.startup.simnibs_bin_path));
        if ~isempty(info.ld_library_path) && ~any(strcmp(info.ld_library_path, ...
                strsplit(strjoin(parts, ':'), ':')))
            parts{end+1} = info.ld_library_path;
        end
    end
    ld = strjoin(parts, ':');
end
