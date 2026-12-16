function [deq_mm, info] = tic_beam_diameter_mm(tr, trans_pos, focus_pos, skull_mask, res_mm)
% TIC_BEAM_DIAMETER_MM  Equivalent aperture D_eq of the TIC at the outer skull surface
%
% ITRUSST (Aubry et al., 2025, section 2.2.2 and Fig. 1) defines D_eq for
% TUS as the diameter of the acoustic beam on the outer surface of the
% skull. The beam is modelled as the cone from the aperture rim to the focus:
%
%     D_eq = D * L / h
%
%   D  aperture diameter (largest elem_od_mm, or outer_diameter_mm /
%      aperture_diameter_mm)
%   h  distance from the rim plane to the focus along the beam axis; the rim
%      plane lies D-sagitta R - sqrt(R^2 - (D/2)^2) in front of the bowl apex
%      (R = curv_radius_mm; 0 for a flat aperture)
%   L  distance from the first skull voxel on the beam axis (apex -> focus)
%      to the focus
%
% The axis is sampled every quarter voxel from the apex (trans_pos) to the
% focus (focus_pos). D_eq is clamped to [0, D]. When the axis meets no skull
% (water, phantoms without bone, 2-D grids) deq_mm is NaN and COMPUTE_TIC
% uses the aperture diameter.
%
% Use as:
%   [deq_mm, info] = tic_beam_diameter_mm(tr, trans_pos, focus_pos, skull_mask, res_mm)
%
% Input:
%   tr         - transducer struct (parameters.transducer(i))
%   trans_pos  - bowl apex in grid voxels (1-based)
%   focus_pos  - focus in grid voxels (1-based)
%   skull_mask - logical skull mask on the grid ([] when none)
%   res_mm     - grid resolution [mm]
%
% Output:
%   deq_mm - D_eq [mm], or NaN when the beam axis meets no skull
%   info   - struct: aperture_mm, h_mm, L_mm, entry_vox, note
%
% See also: COMPUTE_TIC, ACOUSTIC_ANALYSIS

    arguments
        tr         (1,1) struct
        trans_pos  (1,:) double
        focus_pos  (1,:) double
        skull_mask
        res_mm     (1,1) double {mustBePositive}
    end

    deq_mm = NaN;
    info = struct('aperture_mm', NaN, 'h_mm', NaN, 'L_mm', NaN, 'entry_vox', [], 'note', '');

    [D, R] = local_aperture(tr);
    info.aperture_mm = D;
    if isnan(D) || D <= 0
        info.note = 'no aperture diameter';
        return
    end
    if isempty(skull_mask) || ~any(skull_mask(:)) || numel(trans_pos) ~= 3 || ndims(skull_mask) ~= 3
        info.note = 'no skull on the grid: D_eq = aperture';
        return
    end

    axis_vox = focus_pos - trans_pos;
    d_tf_mm = norm(axis_vox) * res_mm;
    if d_tf_mm <= 0
        info.note = 'focus at the apex';
        return
    end
    sag_mm = 0;
    if isfinite(R) && R >= D / 2
        sag_mm = R - sqrt(R^2 - (D / 2)^2);
    end
    h_mm = d_tf_mm - sag_mm;
    info.h_mm = h_mm;
    if h_mm <= 0
        info.note = 'focus inside the bowl';
        return
    end

    n = max(2, ceil(4 * norm(axis_vox)) + 1);
    t = linspace(0, 1, n)';
    pts = round(trans_pos + t .* axis_vox);
    sz = size(skull_mask);
    inside = all(pts >= 1, 2) & all(pts <= sz, 2);
    hit = false(n, 1);
    idx = sub2ind(sz, pts(inside, 1), pts(inside, 2), pts(inside, 3));
    hit(inside) = skull_mask(idx);
    k = find(hit, 1);
    if isempty(k)
        info.note = 'beam axis meets no skull: D_eq = aperture';
        return
    end
    info.entry_vox = pts(k, :);
    L_mm = (1 - t(k)) * d_tf_mm;
    info.L_mm = L_mm;
    deq_mm = min(D, max(0, D * L_mm / h_mm));
    info.note = 'D_eq = beam cone (rim to focus) at the outer skull surface on the beam axis';
end

function [D, R] = local_aperture(tr)
% Aperture diameter and curvature radius [mm] of an annular or matrix transducer.
    D = NaN; R = Inf;
    if ~isfield(tr, 'type') || ~isfield(tr, char(tr.type)), return; end
    sub = tr.(char(tr.type));
    if isfield(sub, 'elem_od_mm') && ~isempty(sub.elem_od_mm)
        D = max(double(sub.elem_od_mm(:)));
    elseif isfield(sub, 'outer_diameter_mm') && ~isempty(sub.outer_diameter_mm)
        D = double(sub.outer_diameter_mm);
    elseif isfield(sub, 'aperture_diameter_mm') && ~isempty(sub.aperture_diameter_mm)
        D = double(sub.aperture_diameter_mm);
    end
    if isfield(sub, 'curv_radius_mm') && ~isempty(sub.curv_radius_mm) && isfinite(sub.curv_radius_mm)
        R = double(sub.curv_radius_mm);
    end
end
