function filename = head_cache_filename(parameters, cache_dir)
% HEAD_CACHE_FILENAME  Head-preprocessing cache file of a run (PREPROC_HEAD)
%
% <cache_dir>/sub-XXX_<medium>_cropped_smoothed<affix>.mat, with
% io.preproc_affix when set (a run that reuses another run's head model) and
% io.output_affix otherwise ('' when neither is set), as GRID_CACHE_FILENAME.
%
% Use as:
%   filename = head_cache_filename(parameters)
%   filename = head_cache_filename(parameters, cache_dir)
%
% Input:
%   parameters - PRESTUS parameter struct
%   cache_dir  - cache folder (default: io.dir_cache, else <output dir>/cache)
%
% Output:
%   filename   - full path of the cache file
%
% See also: PREPROC_HEAD, GRID_CACHE_FILENAME, UNCERTAINTY_PIPELINE

arguments
    parameters (1,1) struct
    cache_dir  {mustBeTextScalar} = ''
end

    io = struct();
    if isfield(parameters, 'io'); io = parameters.io; end
    if isfield(io, 'preproc_affix')
        affix = io.preproc_affix;
    elseif isfield(io, 'output_affix')
        affix = io.output_affix;
    else
        affix = '';
    end
    if isempty(affix); affix = ''; end
    if strlength(cache_dir) == 0
        if isfield(io, 'dir_cache') && ~isempty(io.dir_cache)
            cache_dir = io.dir_cache;
        else
            cache_dir = fullfile(get_output_dir(parameters), 'cache');
        end
    end
    filename = fullfile(char(cache_dir), sprintf('sub-%03d_%s_cropped_smoothed%s.mat', ...
        parameters.subject_id, parameters.simulation.medium, char(affix)));
end
