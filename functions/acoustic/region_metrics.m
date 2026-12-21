function row = region_metrics(row, parameters, nii, main_csv)
% REGION_METRICS  Target-ROI, off-target-brain, and control-ROI metrics from the MNI maps
%
% Extends the targeting row (TARGETING_ANALYSIS) with exposure statistics in
% three regions and contrasts between them. Every column is always written
% (NaN when an input is missing), so rows of different runs stack.
%
%   Regions (MNI space)
%     roi_     target ROI, analysis.target_roi_mni
%     offtgt_  off-target brain: brain voxels of the MNI medium_masks map
%              farther than analysis.offtarget_margin_mm (default 5 mm) from
%              the target ROI; needs the target ROI
%     ctrl_    control ROI, analysis.control_roi_mni
%   Per region and map: <region>_<q>_mean, _max, _nearmax, with q =
%     I      intensity (Ipa map, else Itp; row.intensity_quantity) [W/cm²]
%     P      peak pressure [Pa]
%     MI     mechanical index
%     riseT  temperature rise above baseline (heatrise map) [°C]
%     CEM43  thermal dose, k-Wave form [min]
%   nearmax is the lowest value within the hottest analysis.near_max_mm3
%   (default 1 mm³) of the region (REGION_STATS).
%   Overlap with the -3 dB focal volume
%     roi_dice                2·overlap / (ROI volume + focal volume)
%     ctrl_volume_mm3, ctrl_overlap_mm3, ctrl_focal_fraction, ctrl_coverage
%     offtgt_volume_mm3
%   Contrasts (ratios; NaN when the denominator is missing or not positive)
%     roi_vs_skin_P           roi_P_mean / P_nearmax_skin of the main CSV.
%                             The skin term comes from the simulation grid,
%                             the ROI term from the MNI map, which smooths
%                             peaks slightly.
%     roi_vs_offtgt_P, roi_vs_offtgt_I   roi mean / offtgt nearmax
%     roi_vs_ctrl_I, roi_vs_ctrl_P, roi_vs_ctrl_riseT   roi mean / ctrl mean
%     coverage_diff_ctrl      roi_coverage - ctrl_coverage
%
% Use as:
%   row = region_metrics(row, parameters, nii, main_csv)
%
% Input:
%   row        - targeting row (struct) after the roi_* block
%   parameters - PRESTUS config of the run (analysis.*, medium_properties)
%   nii        - function handle (space, type) -> NIfTI file name
%   main_csv   - the run's metrics CSV (for P_nearmax_skin); '' to skip
%
% Output:
%   row - input with the region columns added
%
% See also: TARGETING_ANALYSIS, REGION_STATS, SAMPLE_VOLUME_AT_WORLD

arguments
    row (1,1) struct
    parameters (1,1) struct
    nii (1,1) function_handle
    main_csv = ''
end

    quantities = {'I', 'P', 'MI', 'riseT', 'CEM43'};
    stats      = {'mean', 'max', 'nearmax'};
    regions    = {'roi', 'offtgt', 'ctrl'};
    for r = 1:numel(regions)
        for q = 1:numel(quantities)
            for s = 1:numel(stats)
                row.(sprintf('%s_%s_%s', regions{r}, quantities{q}, stats{s})) = NaN;
            end
        end
    end
    extra = {'roi_dice', 'offtgt_volume_mm3', 'ctrl_volume_mm3', 'ctrl_overlap_mm3', ...
             'ctrl_focal_fraction', 'ctrl_coverage', 'roi_vs_skin_P', 'roi_vs_offtgt_P', ...
             'roi_vs_offtgt_I', 'roi_vs_ctrl_I', 'roi_vs_ctrl_P', 'roi_vs_ctrl_riseT', ...
             'coverage_diff_ctrl'};
    for k = 1:numel(extra); row.(extra{k}) = NaN; end

    near_max_mm3 = analysis_value(parameters, 'near_max_mm3', 1);
    margin_mm    = analysis_value(parameters, 'offtarget_margin_mm', 5);

    % MNI maps, read once
    maps = struct();
    maps.I     = read_map({nii('MNI', 'Ipa'), nii('MNI', 'Itp')});
    maps.P     = read_map({nii('MNI', 'pressure')});
    maps.MI    = read_map({nii('MNI', 'MI')});
    maps.riseT = read_map({nii('MNI', 'heatrise')});
    maps.CEM43 = read_map({nii('MNI', 'CEM43')});

    focal = read_map({nii('MNI', 'focal_mask_3dB')});
    focal_vol_mm3 = NaN;
    if ~isempty(focal)
        focal.vol = focal.vol > 0;
        focal_vol_mm3 = nnz(focal.vol) * voxel_volume(focal.hdr);
    end

    %% Target ROI
    roi = read_roi(parameters, 'target_roi_mni');
    if ~isempty(roi)
        row = add_stats(row, 'roi', maps, quantities, roi.pts, roi.vox_mm3, near_max_mm3);
        if isfinite(row.roi_overlap_mm3) && isfinite(focal_vol_mm3)
            row.roi_dice = 2 * row.roi_overlap_mm3 / (row.roi_volume_mm3 + focal_vol_mm3);
        end
    end

    %% Off-target brain
    if ~isempty(roi)
        [pts, vox_mm3] = offtarget_points(parameters, nii('MNI', 'medium_masks'), roi, margin_mm);
        if ~isempty(vox_mm3)
            row.offtgt_volume_mm3 = size(pts, 1) * vox_mm3;
            row = add_stats(row, 'offtgt', maps, quantities, pts, vox_mm3, near_max_mm3);
        end
    end

    %% Control ROI
    ctrl = read_roi(parameters, 'control_roi_mni');
    if ~isempty(ctrl)
        row.ctrl_volume_mm3 = size(ctrl.pts, 1) * ctrl.vox_mm3;
        if ~isempty(focal)
            [i, j, k] = ind2sub(size(focal.vol), find(focal.vol));
            in_ctrl = sample_volume_at_world(ctrl.vol, ctrl.hdr, grid_to_ras([i j k], focal.hdr)) > 0;
            row.ctrl_overlap_mm3    = nnz(in_ctrl) * voxel_volume(focal.hdr);
            row.ctrl_focal_fraction = nnz(in_ctrl) / max(1, numel(in_ctrl));
            row.ctrl_coverage       = min(1, row.ctrl_overlap_mm3 / row.ctrl_volume_mm3);
        end
        row = add_stats(row, 'ctrl', maps, quantities, ctrl.pts, ctrl.vox_mm3, near_max_mm3);
    end

    %% Contrasts
    skin_P = NaN;
    if ~isempty(main_csv) && isfile(main_csv)
        try
            t = readtable(main_csv);
            if ismember('P_nearmax_skin', t.Properties.VariableNames)
                skin_P = double(t.P_nearmax_skin(end));
            end
        catch
            % a missing or unreadable metrics CSV leaves the contrast NaN
        end
    end
    row.roi_vs_skin_P      = ratio(row.roi_P_mean, skin_P);
    row.roi_vs_offtgt_P    = ratio(row.roi_P_mean, row.offtgt_P_nearmax);
    row.roi_vs_offtgt_I    = ratio(row.roi_I_mean, row.offtgt_I_nearmax);
    row.roi_vs_ctrl_I      = ratio(row.roi_I_mean, row.ctrl_I_mean);
    row.roi_vs_ctrl_P      = ratio(row.roi_P_mean, row.ctrl_P_mean);
    row.roi_vs_ctrl_riseT  = ratio(row.roi_riseT_mean, row.ctrl_riseT_mean);
    if isfield(row, 'roi_coverage')
        row.coverage_diff_ctrl = row.roi_coverage - row.ctrl_coverage;
    end
end

% =========================================================================
function row = add_stats(row, prefix, maps, quantities, pts, vox_mm3, near_max_mm3)
% Mean, max, and near-max of each map sampled at the region's points; each
% point stands for one region voxel of vox_mm3.
    for q = 1:numel(quantities)
        m = maps.(quantities{q});
        if isempty(m); continue; end
        v = sample_volume_at_world(m.vol, m.hdr, pts);
        s = region_stats(v, vox_mm3, near_max_mm3);
        row.(sprintf('%s_%s_mean', prefix, quantities{q}))    = s.mean;
        row.(sprintf('%s_%s_max', prefix, quantities{q}))     = s.max;
        row.(sprintf('%s_%s_nearmax', prefix, quantities{q})) = s.nearmax;
    end
end

function [pts, vox_mm3] = offtarget_points(parameters, masks_file, roi, margin_mm)
% Brain voxels of the MNI medium_masks map farther than margin_mm from the ROI.
% The ROI is resampled (nearest neighbour) onto that grid inside its bounding
% box widened by the margin, then dilated by a Euclidean distance transform.
    pts = zeros(0, 3); vox_mm3 = [];
    if ~isfile(masks_file); return; end
    if ~isfield(parameters, 'medium_properties'); return; end
    brain_i = find(strcmp(fieldnames(parameters.medium_properties), 'brain'));
    if isempty(brain_i); return; end
    hdr = niftiinfo(masks_file);
    labels = niftiread(hdr);
    brain = labels == brain_i;
    if ~any(brain(:)); return; end
    sz = size(brain);
    vox = abs(double(hdr.PixelDimensions(1:3)));
    if max(vox) - min(vox) > 0.01 * max(vox)
        warning('region_metrics:anisotropic', ...
            'MNI grid is anisotropic (%s mm); the off-target margin uses the mean voxel size.', ...
            num2str(vox));
    end
    vox_mm = mean(vox);

    % ROI on the medium_masks grid, inside its widened bounding box
    roi_vox = round([roi.pts, ones(size(roi.pts, 1), 1)] / hdr.Transform.T);
    roi_vox = roi_vox(:, 1:3) + 1;
    pad = ceil(margin_mm / vox_mm) + ceil(max(abs(double(roi.hdr.PixelDimensions(1:3)))) / vox_mm) + 1;
    lo = max(1, min(roi_vox, [], 1) - pad);
    hi = min(sz, max(roi_vox, [], 1) + pad);
    roi_g = false(sz);
    if all(hi >= lo)
        [i, j, k] = ndgrid(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3));
        box = [i(:) j(:) k(:)];
        inside = sample_volume_at_world(roi.vol, roi.hdr, grid_to_ras(box, hdr)) > 0;
        roi_g(sub2ind(sz, box(inside, 1), box(inside, 2), box(inside, 3))) = true;
    end
    near = false(sz);
    if any(roi_g(:))
        near = bwdist(roi_g) * vox_mm <= margin_mm;
    end
    off = brain & ~near;
    [i, j, k] = ind2sub(sz, find(off));
    pts = grid_to_ras([i j k], hdr);
    vox_mm3 = voxel_volume(hdr);
end

function r = read_roi(parameters, key)
    r = [];
    if ~isfield(parameters, 'analysis') || ~isfield(parameters.analysis, key); return; end
    f = char(string(parameters.analysis.(key)));
    if isempty(f); return; end
    if ~isfile(f)
        warning('region_metrics:roiMissing', 'analysis.%s not found: %s', key, f);
        return
    end
    hdr = niftiinfo(f);
    vol = niftiread(hdr) > 0;
    if ~any(vol(:)); return; end
    [i, j, k] = ind2sub(size(vol), find(vol));
    r = struct('vol', vol, 'hdr', hdr, 'pts', grid_to_ras([i j k], hdr), ...
               'vox_mm3', voxel_volume(hdr));
end

function m = read_map(files)
% First existing file of the list, as struct(vol, hdr); [] when none exists
    m = [];
    for f = 1:numel(files)
        if isfile(files{f})
            hdr = niftiinfo(files{f});
            m = struct('vol', niftiread(hdr), 'hdr', hdr);
            return
        end
    end
end

function v = analysis_value(parameters, key, default)
    v = default;
    if isfield(parameters, 'analysis') && isfield(parameters.analysis, key) ...
            && ~isempty(parameters.analysis.(key))
        v = double(parameters.analysis.(key));
    end
end

function r = ratio(a, b)
    if isfinite(a) && isfinite(b) && b > 0
        r = a / b;
    else
        r = NaN;
    end
end

function v = voxel_volume(hdr)
    v = abs(det(hdr.Transform.T(1:3, 1:3)));
end
