function [idx, vox, names] = thermal_probe_index(parameters, grid_size, transf)
% THERMAL_PROBE_INDEX  Grid voxels whose temperature is recorded at every thermal step
%
% The focus of every transducer (parameters.transducer(i).focus_pos, already in
% grid voxels at the thermal stage), then the rows of thermal.record_pos
% (T1 voxels, as transducer.focus_pos in the config; mapped onto the grid with
% transf). Points outside the grid, or with the wrong number of coordinates,
% are dropped with a warning (prestus:thermalProbeOutside).
%
% Use as:
%   [idx, vox, names] = thermal_probe_index(parameters, size(T), transf)
%
% Input:
%   parameters - PRESTUS config at the thermal stage (grid-space transducer positions)
%   grid_size  - size of the thermal grid (2 or 3 elements)
%   transf     - T1 voxels -> thermal grid voxels, row-vector convention
%                ([grid 1] = [t1 1] * transf; THERMAL_SIMULATION's transf).
%                Empty (phantom and water grids, no T1): record_pos are
%                taken as grid voxels.
%
% Output:
%   idx   - linear indices into the thermal grid [n x 1]
%   vox   - the points' grid voxels [n x numel(grid_size)]
%   names - 'focus_t1', 'focus_t2', ..., 'point_1', ... [n x 1 cell]
%
% See also: THERMAL_SIMULATION, THERMAL_UPDATE_TIMESERIES

    if nargin < 3; transf = []; end
    nd = numel(grid_size);
    vox = zeros(0, nd); names = {};
    if isfield(parameters, 'transducer')
        for ti = 1:numel(parameters.transducer)
            if isfield(parameters.transducer(ti), 'focus_pos')
                vox(end+1, :) = pad_point(parameters.transducer(ti).focus_pos, nd); %#ok<AGROW>
                names{end+1, 1} = sprintf('focus_t%d', ti); %#ok<AGROW>
            end
        end
    end
    if isfield(parameters, 'thermal') && isfield(parameters.thermal, 'record_pos') ...
            && ~isempty(parameters.thermal.record_pos)
        P = double(parameters.thermal.record_pos);
        if isvector(P); P = P(:)'; end
        for k = 1:size(P, 1)
            p = pad_point(P(k, :), nd);
            if ~isempty(transf) && all(isfinite(p))
                g = [p 1] * transf;
                p = g(1:nd);
            end
            vox(end+1, :) = p; %#ok<AGROW>
            names{end+1, 1} = sprintf('point_%d', k); %#ok<AGROW>
        end
    end

    vox = round(vox);
    ok = all(isfinite(vox), 2) & all(vox >= 1, 2) & all(vox <= grid_size(:)', 2);
    if any(~ok)
        warning('prestus:thermalProbeOutside', ...
            'Thermal time series: %d point(s) outside the %s grid are not recorded (%s).', ...
            nnz(~ok), mat2str(grid_size(:)'), strjoin(names(~ok)', ', '));
    end
    vox = vox(ok, :); names = names(ok);
    if isempty(vox)
        idx = zeros(0, 1);
    else
        c = num2cell(vox, 1);
        idx = sub2ind(grid_size(:)', c{:});
    end
end

function p = pad_point(p, nd)
% A point with the wrong number of coordinates becomes NaN (dropped).
    p = double(p(:)');
    if numel(p) ~= nd; p = nan(1, nd); end
end
