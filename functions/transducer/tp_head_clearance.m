function out = tp_head_clearance(medium_masks, water_label, trans_pos, axis_v, geom, voxel_mm, options)
% TP_HEAD_CLEARANCE  Gap between a transducer's exit plane and the head, within its aperture
%
% Samples the label map in a cylinder of the transducer's aperture radius
% around its beam axis, from behind the bowl apex to in front of the exit
% plane, and returns the signed distance from the exit plane to the nearest
% head voxel (any label other than water). A positive gap is coupling
% medium between exit plane and head; a negative gap means head tissue lies
% behind the exit plane, inside the bowl or the housing, and the transducer
% would have to move outward by -gap_mm to clear it.
%
% Use as:
%   out = tp_head_clearance(medium_masks, water_label, trans_pos, axis_v, geom, voxel_mm)
%   out = tp_head_clearance(..., 'BehindMm', 10, 'AheadMm', 30)
%
% Input:
%   medium_masks - [Nx x Ny x Nz] label map (simulation grid)
%   water_label  - label of water (coupling medium); label 0 also counts as water
%   trans_pos    - [1 x 3] bowl apex, voxel indices (1-based)
%   axis_v       - [1 x 3] beam direction (apex towards the head), any length
%   geom         - transducer geometry (tr.(tr.type)): curv_radius_mm,
%                  dist_geom_ep_mm, and elem_od_mm (annular) or
%                  outer_diameter_mm (matrix)
%   voxel_mm     - isotropic voxel size [mm]
%   options.BehindMm - how far behind the apex the housing is checked [mm] (default 10)
%   options.AheadMm  - how far in front of the exit plane the gap is searched [mm] (default 30)
%
% Output: struct with fields
%   gap_mm     - exit plane to the nearest head voxel along the axis [mm];
%                negative: overlap; NaN: no head within AheadMm
%   saturated  - true when head tissue fills the rearmost slab checked, so
%                the overlap is at least -gap_mm (transducer inside the head)
%   radius_mm  - aperture radius used [mm]
%   exit_mm    - apex to exit plane [mm] (EXIT_PLANE_DEPTH_MM)
%
% See also: CHECK_TRANSDUCER_HEAD_CLEARANCE, EXIT_PLANE_DEPTH_MM, TRANSDUCER_SCALP_GEOMETRY

arguments
    medium_masks {mustBeNumeric}
    water_label  (1,1) double
    trans_pos    (1,3) double
    axis_v       (1,3) double
    geom         struct
    voxel_mm     (1,1) double {mustBePositive}
    options.BehindMm (1,1) double {mustBeNonnegative} = 10
    options.AheadMm  (1,1) double {mustBeNonnegative} = 30
end

    u = axis_v / norm(axis_v);
    if isfield(geom, 'outer_diameter_mm') && ~isempty(geom.outer_diameter_mm)
        radius_mm = geom.outer_diameter_mm / 2;
    else
        radius_mm = max(geom.elem_od_mm) / 2;
    end
    exit_mm = exit_plane_depth_mm(geom);

    % Orthonormal basis across the beam
    [~, k] = min(abs(u));
    e1 = zeros(1, 3); e1(k) = 1;
    e1 = e1 - dot(e1, u) * u;  e1 = e1 / norm(e1);
    e2 = cross(u, e1);

    % Disk of the aperture, one sample per voxel; slabs every half voxel
    r = -radius_mm:voxel_mm:radius_mm;
    [a, b] = ndgrid(r, r);
    in = a.^2 + b.^2 <= radius_mm^2;
    disk = (a(in) * e1 + b(in) * e2) / voxel_mm;             % [M x 3] voxels
    s = (-(exit_mm + options.BehindMm):voxel_mm / 2:options.AheadMm)';   % re exit plane [mm]

    sz = size(medium_masks);
    head_in_slab = false(numel(s), 1);
    for i = 1:numel(s)
        c = trans_pos + u * (exit_mm + s(i)) / voxel_mm;
        idx = round(disk + c);
        ok = all(idx >= 1, 2) & idx(:, 1) <= sz(1) & idx(:, 2) <= sz(2) & idx(:, 3) <= sz(3);
        if ~any(ok), continue; end
        lab = medium_masks(sub2ind(sz, idx(ok, 1), idx(ok, 2), idx(ok, 3)));
        head_in_slab(i) = any(lab ~= water_label & lab ~= 0);
    end

    first = find(head_in_slab, 1);
    out = struct('gap_mm', NaN, 'saturated', false, 'radius_mm', radius_mm, 'exit_mm', exit_mm);
    if ~isempty(first)
        out.gap_mm = s(first);
        out.saturated = first == 1;
    end
end
