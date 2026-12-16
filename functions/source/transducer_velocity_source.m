function source = transducer_velocity_source(source, kgrid, medium, parameters, offset)
% TRANSDUCER_VELOCITY_SOURCE  Turn the transducer's pressure source into a normal-velocity source
%
% k-Wave takes one pressure-source mode per simulation. Air modelled as a
% pressure-release region (headmodel.air_cavities.model 'pressure_off')
% is a Dirichlet pressure source, so the transducer moves to the velocity
% source: each source point drives the particle velocity along the bowl's
% inward normal (towards its centre of curvature) with amplitude p/(rho*c),
% the plane-wave relation, so the radiated pressure along the normal matches
% the additive pressure source it replaces. Like the additive pressure source,
% an additive velocity source is transparent to returning waves.
%
% Each source point belongs to the transducer whose bowl (sphere of
% curv_radius_mm around its geometric focus) lies closest; flat transducers
% use their beam axis as the normal. Dense signal matrices and CWSourceMatrix
% objects are both scaled per row, without materialising the latter.
%
% Use as:
%   source = transducer_velocity_source(source, kgrid, medium, parameters)
%   source = transducer_velocity_source(source, kgrid, medium, parameters, offset)
%
% Input:
%   source     - k-Wave source with p_mask and p (rows in find(p_mask) order)
%   kgrid      - kWaveGrid (2D or 3D)
%   medium     - k-Wave medium (sound_speed, density: scalars or grid arrays)
%   parameters - PRESTUS config; transducer(i).trans_pos / focus_pos in voxels of
%                the grid these positions were set for, grid.resolution_mm, and
%                transducer(i).annular.curv_radius_mm
%   offset     - [1 x dim] voxel offset of kgrid within that grid (e.g. the
%                free-water baseline box, WATER_BASELINE_BOX); default zeros
%
% Output:
%   source     - u_mask, ux, uy (, uz) and u_mode; p, p_mask and p_mode removed
%
% See also: AIR_PRESSURE_OFF_SOURCE, WATER_BASELINE_BOX, CWSOURCEMATRIX

arguments
    source     (1,1) struct
    kgrid
    medium     (1,1) struct
    parameters (1,1) struct
    offset     = []
end

    dim = kgrid.dim;
    if isempty(offset), offset = zeros(1, dim); end
    offset = double(offset(:)');
    if ~isfield(source, 'p_mask') || ~isfield(source, 'p')
        error('transducer_velocity_source:noPressureSource', ...
            'Expected the transducer as a pressure source (source.p_mask, source.p).');
    end
    res = parameters.grid.resolution_mm;

    idx = find(source.p_mask);
    sub = cell(1, dim);
    [sub{:}] = ind2sub(size(source.p_mask), idx);
    X = double([sub{:}]);                                     % [n x dim] voxels

    % Normal of every source point: the nearest transducer's bowl
    n_tr = numel(parameters.transducer);
    dist = inf(numel(idx), n_tr);
    nrm  = cell(1, n_tr);
    for t = 1:n_tr
        tr = parameters.transducer(t);
        tp = double(tr.trans_pos(1:dim)) - offset;
        fp = double(tr.focus_pos(1:dim)) - offset;
        a  = (fp - tp) / norm(fp - tp);
        R  = Inf;
        if isfield(tr, tr.type) && isfield(tr.(tr.type), 'curv_radius_mm')
            R = double(tr.(tr.type).curv_radius_mm) / res;
        end
        if isfinite(R)
            c = tp + a * R;                                   % centre of curvature
            v = c - X;
            r = sqrt(sum(v.^2, 2));
            dist(:, t) = abs(r - R);
            nrm{t} = v ./ max(r, eps);
        else
            dist(:, t) = abs((X - tp) * a');
            nrm{t} = repmat(a, numel(idx), 1);
        end
    end
    [~, owner] = min(dist, [], 2);
    n = zeros(numel(idx), dim);
    for t = 1:n_tr
        n(owner == t, :) = nrm{t}(owner == t, :);
    end

    % p -> u along the normal: u = p / (rho c)
    Z = at_points(medium.density, idx) .* at_points(medium.sound_speed, idx);
    comps = {'ux', 'uy', 'uz'};
    p = source.p;
    for d = 1:dim
        source.(comps{d}) = p .* (n(:, d) ./ Z);
    end
    source.u_mask = source.p_mask;
    mode = 'additive';
    if isfield(source, 'p_mode') && ~isempty(source.p_mode), mode = char(source.p_mode); end
    source.u_mode = mode;
    source = rmfield(source, intersect(fieldnames(source), {'p', 'p_mask', 'p_mode'}));
end

function v = at_points(field, idx)
% Property at the source points (scalar or grid array)
    if isscalar(field)
        v = double(field) * ones(numel(idx), 1);
    else
        v = double(field(idx));
        v = v(:);
    end
end
