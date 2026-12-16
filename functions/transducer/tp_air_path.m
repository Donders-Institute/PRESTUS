function [tpos, air] = tp_air_path(tpos, img, img_header, parameters, m2m_folder, voxel_size)
% TP_AIR_PATH  Internal air on the beam path of each heuristic candidate
%
% Adds two columns to the candidate table of the heuristic placement: the
% largest share of a beam cross-section that lies in internal air (sinuses,
% nasal cavity, mastoid air cells) between the exit plane and the target
% (air_frac_max), and the share of the whole path volume (air_frac_vol).
% The beam is approximated by a cone from the exit-plane aperture
% (transducer elem_od_mm) to the target, sampled every voxel along the axis
% on a 37-point disk. air_frac_max has the meaning of the simulation's
% aircav_beam_frac_max, so placement.heuristic.criterion_air and
% headmodel.air_cavities.warn_beam_fraction can share a value; the
% simulation's -6 dB beam is narrower near the exit plane and wider at the
% focus than the cone.
%
% The air mask follows headmodel.air_cavities.source: 'simnibs' reads the
% charm labelling (segmentation/labeling.nii.gz, labels simnibs_labels),
% which shares the voxel grid of final_tissues.nii.gz; 'segmentation' takes
% the labels in headmodel.air_cavities.labels from the segmentation. Other
% sources ('hu', 'none') and a missing labelling give NaN columns.
%
% Use as:
%   [tpos, air] = tp_air_path(tpos, img, img_header, parameters, m2m_folder, voxel_size)
%
% Input:
%   tpos       - candidate table (TP_EVALUATE_CANDIDATE_POSITIONS); idx is the
%                linear index of the scalp voxel, targ_x/y/z the target voxel
%   img        - final_tissues volume the candidates were found in
%   img_header - its niftiinfo header
%   parameters - PRESTUS config (transducer(1), placement.skin_gap_mm,
%                headmodel.air_cavities)
%   m2m_folder - SimNIBS m2m folder of the subject
%   voxel_size - voxel size of img [mm]
%
% Output:
%   tpos - the table with columns air_frac_max and air_frac_vol
%   air  - logical air mask on the grid of img ([] when unavailable)
%
% See also: TP_SELECT_HEURISTIC_POSITION, TRANSDUCER_SCALP_GEOMETRY, AIR_CAVITY_METRICS

    n = height(tpos);
    [air, note] = air_mask(img, img_header, parameters, m2m_folder);
    if isempty(air)
        tpos.air_frac_max = nan(n, 1);
        tpos.air_frac_vol = nan(n, 1);
        fprintf('[TP] Air on the beam path not evaluated: %s.\n', note);
        return
    end

    tr = parameters.transducer(1);
    skin_gap_mm = 5;
    if isfield(parameters, 'placement') && isfield(parameters.placement, 'skin_gap_mm') ...
            && ~isempty(parameters.placement.skin_gap_mm)
        skin_gap_mm = parameters.placement.skin_gap_mm;
    end
    [sx, sy, sz] = ind2sub(size(img), double(tpos.idx));
    target = double([tpos.targ_x(1), tpos.targ_y(1), tpos.targ_z(1)]);
    [~, ~, ex_plane] = transducer_scalp_geometry([sx, sy, sz], target, tr, voxel_size, skin_gap_mm);
    ex_plane = double(gather(ex_plane));
    radius_vox = max(tr.(tr.type).elem_od_mm) / 2 / voxel_size;

    % Unit disk: centre plus rings of 6, 12 and 18 points
    a = 0; b = 0;
    for ring = 1:3
        th = (0:6*ring-1)' * 2*pi / (6*ring);
        a = [a; ring/3 * cos(th)]; %#ok<AGROW>
        b = [b; ring/3 * sin(th)]; %#ok<AGROW>
    end
    dims = size(air);
    frac_max = zeros(n, 1);
    frac_vol = zeros(n, 1);
    for i = 1:n
        v = target - ex_plane(i, :);
        L = norm(v);
        if L < 1, continue; end
        u = v / L;
        [e1, e2] = orthonormal_pair(u);
        t = (0:floor(L) - 1)';                                  % depth from the exit plane [voxels]
        r = max(radius_vox * (1 - t / L), 1);                   % cone, at least one voxel wide
        nt = numel(t); nd = numel(a);
        off_a = r * a'; off_b = r * b';                         % [nt x nd]
        P = reshape(ex_plane(i, :), 1, 1, 3) + reshape(t * u, nt, 1, 3) ...
            + reshape(off_a, nt, nd, 1) .* reshape(e1, 1, 1, 3) ...
            + reshape(off_b, nt, nd, 1) .* reshape(e2, 1, 1, 3);
        P = round(reshape(P, [], 3));
        inside = all(P >= 1, 2) & all(P <= dims, 2);
        hit = false(size(P, 1), 1);
        hit(inside) = air(sub2ind(dims, P(inside, 1), P(inside, 2), P(inside, 3)));
        share = mean(reshape(hit, nt, nd), 2);                  % per depth
        frac_max(i) = max(share);
        frac_vol(i) = sum(share .* r.^2) / sum(r.^2);
    end
    tpos.air_frac_max = frac_max;
    tpos.air_frac_vol = frac_vol;
    fprintf(['[TP] Air on the beam path: %d of %d candidates have air in a beam cross-section ' ...
             '(largest share %.0f%%).\n'], nnz(frac_max > 0), n, 100 * max(frac_max));
end

function [air, note] = air_mask(img, img_header, parameters, m2m_folder)
    air = [];
    note = '';
    cfg = get_field(parameters, {'headmodel', 'air_cavities'}, struct());
    source = char(get_field(cfg, {'source'}, 'none'));
    switch source
        case 'simnibs'
            f = fullfile(m2m_folder, 'segmentation', 'labeling.nii.gz');
            if ~isfile(f)
                note = sprintf('charm labelling not found (%s)', f);
                return
            end
            hdr = niftiinfo(f);
            if ~isequal(hdr.ImageSize(1:3), size(img, 1:3)) || ...
                    max(abs(hdr.Transform.T(:) - img_header.Transform.T(:))) > 1e-3
                note = 'charm labelling is not on the grid of final_tissues.nii.gz';
                return
            end
            labels = double(get_field(cfg, {'simnibs_labels'}, 501));
            air = ismember(niftiread(f), labels);
        case 'segmentation'
            labels = double(get_field(cfg, {'labels'}, []));
            if isempty(labels)
                note = 'headmodel.air_cavities.labels is empty';
                return
            end
            air = ismember(img, labels);
        otherwise
            note = sprintf('headmodel.air_cavities.source ''%s'' has no mask before the head model', source);
    end
end

function [e1, e2] = orthonormal_pair(u)
    [~, k] = min(abs(u));
    w = zeros(1, 3); w(k) = 1;
    e1 = cross(u, w); e1 = e1 / norm(e1);
    e2 = cross(u, e1);
end
