function filename = grid_cache_filename(parameters)
% GRID_CACHE_FILENAME  Grid cache file of a run (GRID_STAGE)
%
% io.dir_cache/sub-XXX_<medium>_grid_cache<affix>.mat, with io.preproc_affix
% when set (a run that reuses another run's grid) and io.output_affix
% otherwise.
%
% Use as:
%   filename = grid_cache_filename(parameters)
%
% See also: GRID_STAGE, GRID_CACHE_FINGERPRINT

    if isfield(parameters.io, 'preproc_affix')
        affix = parameters.io.preproc_affix;
    else
        affix = parameters.io.output_affix;
    end
    filename = fullfile(parameters.io.dir_cache, sprintf('sub-%03d_%s_grid_cache%s.mat', ...
        parameters.subject_id, parameters.simulation.medium, affix));
end
