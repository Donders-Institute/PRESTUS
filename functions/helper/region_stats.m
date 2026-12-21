function s = region_stats(values, voxel_mm3, near_max_mm3)
% REGION_STATS  Mean, maximum, and volume-based near-maximum of values in a region
%
% The near-maximum is the lowest value within the hottest NEAR_MAX_MM3 of the
% region: the values sorted in descending order, the n-th one, with
% n = ceil(near_max_mm3 / voxel_mm3) voxels (at least near_max_mm3). Unlike a
% percentile it does not depend on how much of a tissue the grid holds, and
% unlike the maximum it is not set by a single voxel, e.g. a staircase voxel
% at a tissue interface. Radiotherapy reports dose the same way (D2cc).
% It is NaN when the region is smaller than near_max_mm3.
%
% Use as:
%   s = region_stats(values, voxel_mm3, near_max_mm3)
%
% Input:
%   values       - numeric vector of the region's voxel values (non-finite
%                  values are ignored)
%   voxel_mm3    - volume of one voxel [mm³]
%   near_max_mm3 - volume of the near-maximum [mm³], e.g. 1
%
% Output:
%   s - struct with fields mean, max, nearmax, volume_mm3 (NaN when empty)
%
% See also: TISSUE_SUMMARY_COLUMNS, REGION_METRICS

arguments
    values {mustBeNumericOrLogical}
    voxel_mm3 (1,1) double {mustBePositive}
    near_max_mm3 (1,1) double {mustBePositive}
end

    v = double(gather(values(:)));
    v = v(isfinite(v));
    s = struct('mean', NaN, 'max', NaN, 'nearmax', NaN, 'volume_mm3', numel(v) * voxel_mm3);
    if isempty(v); return; end
    s.mean = mean(v);
    s.max  = max(v);
    % 1e-9 keeps an exact multiple (1 mm³ of 0.5 mm voxels = 8) from rounding up
    n = max(1, ceil(near_max_mm3 / voxel_mm3 - 1e-9));
    if n <= numel(v)
        top = maxk(v, n);
        s.nearmax = top(end);
    end
end
