function [tpos, ear] = tp_ear_candidates(tpos, img, img_header, parameters, m2m_folder, voxel_size)
% TP_EAR_CANDIDATES  Outer ear under each heuristic candidate; drop those that cover it
%
% Marks the outer ear on the grid of final_tissues.nii.gz (EAR_MASK, around
% the ear points from the SimNIBS fiducials, EAR_POINTS_RAS) and adds the
% column ear_ml to the candidate table: the outer-ear volume inside the
% candidate's aperture cylinder (transducer elem_od_mm or outer_diameter_mm)
% from 10 mm behind the bowl apex to 20 mm in front of the exit plane, that
% is under or against the transducer face. With
% placement.ears.avoid_in_heuristic (default on), candidates with ear_ml > 0
% are removed. Without the fiducials the column is NaN and no candidate is
% removed.
%
% Use as:
%   [tpos, ear] = tp_ear_candidates(tpos, img, img_header, parameters, m2m_folder, voxel_size)
%
% Input:
%   tpos       - candidate table (TP_EVALUATE_CANDIDATE_POSITIONS); idx is the
%                linear index of the scalp voxel, targ_x/y/z the target voxel
%   img        - final_tissues volume the candidates were found in (charm
%                labels: 0 background, 1 white matter, 2 grey matter, 5 scalp)
%   img_header - its niftiinfo header
%   parameters - PRESTUS config (transducer(1), placement.skin_gap_mm,
%                placement.ears)
%   m2m_folder - SimNIBS m2m folder of the subject
%   voxel_size - voxel size of img [mm]
%
% Output:
%   tpos - the table with column ear_ml [ml]; candidates over the ear
%          removed when placement.ears.avoid_in_heuristic is on
%   ear  - logical outer-ear mask on the grid of img ([] without fiducials)
%
% See also: EAR_MASK, EAR_POINTS_RAS, TP_AIR_PATH, TRANSDUCER_SCALP_GEOMETRY

arguments
    tpos        table
    img         {mustBeNumeric}
    img_header  (1,1) struct
    parameters  (1,1) struct
    m2m_folder  {mustBeTextScalar}
    voxel_size  (1,1) double {mustBePositive}
end

    n = height(tpos);
    ear = [];
    placement = struct();
    if isfield(parameters, 'placement'), placement = parameters.placement; end
    opt = ear_options(placement);
    [ras, note] = ear_points_ras(m2m_folder, opt.posterior_shift_mm);
    if isempty(ras) || n == 0
        tpos.ear_ml = nan(n, 1);
        if isempty(ras)
            fprintf('[TP] Outer ear not checked: %s.\n', note);
        end
        return
    end

    % charm labels -> ear_mask labels: 1 outside, 2 brain, 3 scalp, 4 other tissue
    M = 4 * ones(size(img), 'uint8');
    M(img == 0) = 1;
    M(img == 1 | img == 2) = 2;
    M(img == 5) = 3;
    [ear, info] = ear_mask(M, struct('water', 1, 'brain', 2, 'skin', 3), ...
        ras_to_voxel(ras, img_header), voxel_size, ...
        'SearchRadiusMm', opt.search_radius_mm, 'OpeningRadiusMm', opt.opening_radius_mm);
    [ex, ey, ez] = ind2sub(size(ear), find(ear));
    P = [ex, ey, ez];

    tr = parameters.transducer(1);
    g = tr.(tr.type);
    if isfield(g, 'outer_diameter_mm') && ~isempty(g.outer_diameter_mm)
        radius_mm = g.outer_diameter_mm / 2;
    else
        radius_mm = max(g.elem_od_mm) / 2;
    end
    skin_gap_mm = 5;
    if isfield(placement, 'skin_gap_mm') && ~isempty(placement.skin_gap_mm)
        skin_gap_mm = placement.skin_gap_mm;
    end
    exit_mm = exit_plane_depth_mm(g);
    [sx, sy, sz] = ind2sub(size(img), double(tpos.idx));
    target = double([tpos.targ_x(1), tpos.targ_y(1), tpos.targ_z(1)]);
    [apex, ~, ~, norm_v] = transducer_scalp_geometry([sx, sy, sz], target, tr, voxel_size, skin_gap_mm);
    apex = double(gather(apex));
    norm_v = double(gather(norm_v));

    ear_ml = zeros(n, 1);
    if ~isempty(P)
        reach = hypot(radius_mm, exit_mm + 20) + voxel_size;    % farthest point of the cylinder
        for i = 1:n
            d = (P - apex(i, :)) * voxel_size;                   % [mm] from the apex
            near = sum(d.^2, 2) <= reach^2;
            if ~any(near), continue; end
            d = d(near, :);
            s = d * (-norm_v(i, :))';                            % along the beam
            r = sqrt(max(sum(d.^2, 2) - s.^2, 0));               % from the axis
            ear_ml(i) = nnz(r <= radius_mm & s >= -10 & s <= exit_mm + 20) * voxel_size^3 / 1000;
        end
    end
    tpos.ear_ml = ear_ml;
    fprintf('[TP] Outer ear %s; %d of %d candidates cover it.\n', ...
        strjoin(compose('%.1f ml', [info.volume_ml]), ' and '), nnz(ear_ml > 0), n);
    if opt.avoid_in_heuristic && any(ear_ml > 0)
        if all(ear_ml > 0)
            error('PRESTUS:placement:allCandidatesOnEar', ...
                ['Every heuristic candidate puts the transducer over the outer ear. ' ...
                 'Check the target, or set placement.ears.avoid_in_heuristic to 0.']);
        end
        tpos = tpos(ear_ml == 0, :);
        fprintf('[TP] Removed %d candidates over the outer ear (placement.ears.avoid_in_heuristic).\n', ...
            nnz(ear_ml > 0));
    end
end
