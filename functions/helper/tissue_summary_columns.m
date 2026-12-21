function results = tissue_summary_columns(results, maps, mask, parameters, options)
% TISSUE_SUMMARY_COLUMNS  Per-tissue near-maximum and mean, and global mean, of output maps
%
% For each map and tissue, adds the columns
%
%   <quantity>_nearmax_<tissue>   lowest value within the hottest
%                                 analysis.near_max_mm3 of the tissue
%   <quantity>_mean_<tissue>      mean over the tissue voxels on the grid
%   <quantity>_mean_global        mean over the whole simulated volume
%                                 (with options.Global)
%
% The near-maximum (REGION_STATS) does not depend on the grid extent. The
% means do: they cover only the part of a tissue inside the simulated volume,
% which the crop to the head, the brain margin, and a partial FOV decide, so
% they are not comparable between runs with different grids. Reports mark
% them with an asterisk. On 2-D grids (axisymmetric or planar) a pixel is no
% volume, and every column is NaN.
%
% Use as:
%   results = tissue_summary_columns(results, maps, mask, parameters)
%   results = tissue_summary_columns(..., 'Offset', temp_0, 'Global', false)
%
% Input:
%   results    - struct or one-row table that receives the columns
%   maps       - struct: field name = column quantity (e.g. Ipa, P, MI),
%                value = map on the simulation grid
%   mask       - struct of logical tissue masks (TISSUEMASK_BINARY)
%   parameters - PRESTUS config (grid.resolution_mm, grid.dims,
%                analysis.near_max_mm3, default 1 mm³)
%   options    - name-value pairs:
%     'Tissues' tissue names, fields of mask (default {'brain','skull','skin'})
%     'Offset'  struct of scalars per tissue subtracted from that tissue's
%               values, e.g. thermal.temp_0 for temperature rise (default none)
%     'Global'  add <quantity>_mean_global (default true)
%
% Output:
%   results - input with the columns added
%
% See also: REGION_STATS, ACOUSTIC_ANALYSIS, THERMAL_ANALYSIS, REGION_METRICS

arguments
    results
    maps (1,1) struct
    mask (1,1) struct
    parameters (1,1) struct
    options.Tissues cell = {'brain', 'skull', 'skin'}
    options.Offset = struct()
    options.Global (1,1) logical = true
end

    near_max_mm3 = 1;
    if isfield(parameters, 'analysis') && isfield(parameters.analysis, 'near_max_mm3') ...
            && ~isempty(parameters.analysis.near_max_mm3)
        near_max_mm3 = double(parameters.analysis.near_max_mm3);
    end
    res = double(parameters.grid.resolution_mm);
    is3d = numel(parameters.grid.dims) == 3;
    voxel_mm3 = prod(res .* ones(1, 3));

    quantities = fieldnames(maps);
    for q = 1:numel(quantities)
        name = quantities{q};
        map = maps.(name);
        for t = 1:numel(options.Tissues)
            tissue = options.Tissues{t};
            s = struct('mean', NaN, 'nearmax', NaN);
            if is3d && ndims(map) == 3 && isfield(mask, tissue) && isequal(size(mask.(tissue)), size(map))
                v = map(mask.(tissue));
                if isfield(options.Offset, tissue)
                    v = v - double(options.Offset.(tissue));
                end
                s = region_stats(v, voxel_mm3, near_max_mm3);
            end
            results.(sprintf('%s_nearmax_%s', name, tissue)) = s.nearmax;
            results.(sprintf('%s_mean_%s', name, tissue))    = s.mean;
        end
        if options.Global
            m = NaN;
            if is3d && ndims(map) == 3
                v = double(gather(map(:)));
                m = mean(v(isfinite(v)));
            end
            results.(sprintf('%s_mean_global', name)) = m;
        end
    end
end
