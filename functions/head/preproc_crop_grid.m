function [medium_masks, segmentation_crop, bone_mask_crop, pseudoCT_crop, parameters, trans_pos_final, ...
         focus_pos_final, translation_matrix] = preproc_crop_grid( ...
         parameters, medium_masks, segmentation, bone_mask_img, trans_pos_grid, focus_pos_grid, pseudoCT_img, all_trans_pos_grid, all_focus_pos_grid, head_axes_grid)
% PREPROC_CROP_GRID  Crop 3-D head model to the simulation-relevant region
%
% Crops the full-head model to the box around the head (to the outer skin,
% headmodel.crop_region 'skin') and every transducer bowl (with kWaveArray
% sources, 4 voxels beyond the bowl and 8 behind its apex, where the source is
% spread), adds symmetric
% user padding, sizes the grid for fast FFTs, and applies conditional
% pre/post padding to prevent out-of-bounds access. Along the head's own
% axes (left-right, posterior-anterior, inferior-superior of the planning
% image), each face of the head region ends headmodel.brain_margin_mm beyond
% the grey matter and every focus, which leaves out the nose and front of the
% face; when headmodel.skull_base_margin_mm is set (default empty: no cut), the
% inferior face ends that far below the lowest grey matter (about the foramen
% magnum), which leaves out the neck. Bowls are
% always included and the anatomy inside the box is kept. With crop_region
% 'csf_expansion', tissue farther than headmodel.csf_expansion from CSF is set
% to water first (PREPROC_CROP_ECSF) and there are no plane cuts.
% The PML is always applied outside the returned grid (PMLInside=false).
% Symmetric padding (parameters.headmodel.head_pad_mm) is applied BEFORE
% transducer_setup to prevent out-of-bounds access. Grid dimensions are
% then adjusted to be FFT-efficient: with grid.fft_sizing 'joint' (default)
% grid and PML are sized together (FFT_GRID_SIZE), with 'separate' the grid by
% FIND_MIN_FACTOR and the PML later by k-Wave's getOptimalPMLSize.
%
% Use as:
%   [medium_masks, segmentation_crop, bone_mask_crop, pseudoCT_crop, parameters, trans_pos_final, ...
%    focus_pos_final, translation_matrix] = preproc_crop_grid( ...
%       parameters, medium_masks, segmentation, bone_mask_img, trans_pos_grid, focus_pos_grid)
%   [medium_masks, segmentation_crop, bone_mask_crop, pseudoCT_crop, parameters, trans_pos_final, ...
%    focus_pos_final, translation_matrix] = preproc_crop_grid( ...
%       parameters, medium_masks, segmentation, bone_mask_img, trans_pos_grid, focus_pos_grid, pseudoCT_img)
%   [...] = preproc_crop_grid(..., pseudoCT_img, all_trans_pos_grid, all_focus_pos_grid)
%   [...] = preproc_crop_grid(..., all_focus_pos_grid, head_axes_grid)
%
% Input:
%   parameters     - (1,1) simulation configuration struct
%   medium_masks   - [Nx x Ny x Nz] medium label array
%   segmentation   - [Nx x Ny x Nz] tissue segmentation
%   bone_mask_img  - [Nx x Ny x Nz] binary skull mask
%   trans_pos_grid - [1x3] transducer position in voxel coordinates
%   focus_pos_grid - [1x3] focus position in voxel coordinates
%   pseudoCT_img   - [Nx x Ny x Nz] Hounsfield-unit skull image (optional, [] if unused)
%   all_trans_pos_grid - [N x 3] positions of all transducers, kept inside the
%                        crop (optional, default: zeros(0,3))
%   all_focus_pos_grid - [N x 3] focus positions of all transducers (optional)
%   head_axes_grid - [3x3] rows: the planning image's R, A and S axes in grid
%                    voxels (rows 1-3 of the RAS+ T1 voxel -> grid affine;
%                    optional, [] = no plane cuts)
%
% Output:
%   medium_masks       - cropped medium label array
%   segmentation_crop  - cropped tissue segmentation
%   bone_mask_crop     - cropped binary skull mask
%   pseudoCT_crop      - cropped pseudoCT image ([] when pseudoCT_img is not provided)
%   parameters         - updated struct with .grid.dims = [Nx Ny Nz]
%   trans_pos_final    - [1x3] transducer position in cropped grid
%   focus_pos_final    - [1x3] focus position in cropped grid
%   translation_matrix - [4x4] homogeneous translation matrix
%
% See also: PREPROC_CROP_ECSF, HEAD_SMOOTH_AND_CROP, FFT_GRID_SIZE

if nargin < 7; pseudoCT_img = []; end
if nargin < 8; all_trans_pos_grid = zeros(0,3); end
if nargin < 9; all_focus_pos_grid = zeros(0,3); end
if nargin < 10; head_axes_grid = []; end
crop_region = char(get_field(parameters, {'headmodel', 'crop_region'}, 'skin'));

% === USER SYMMETRIC PADDING (BOTH SIDES) ===
if ~isfield(parameters.headmodel, 'head_pad_mm') || isempty(parameters.headmodel.head_pad_mm)
    parameters.headmodel.head_pad_mm = 0;  % mm
end
pad_voxels = round(parameters.headmodel.head_pad_mm / parameters.grid.resolution_mm);
pad_pre_post = [pad_voxels, pad_voxels, pad_voxels];  % Symmetric BOTH sides

% Track TOTAL pre-padding offset for translation matrix
total_pre_offset = zeros(1,3);

% Apply symmetric padding BEFORE transducer_setup
if any(pad_pre_post > 0)
    segmentation    = pad3_both(segmentation,  pad_pre_post, 0);
    medium_masks    = pad3_both(medium_masks,  pad_pre_post, 0);
    bone_mask_img   = pad3_both(bone_mask_img, pad_pre_post, 0);
    if ~isempty(pseudoCT_img)
        pseudoCT_img = pad3_both(pseudoCT_img, pad_pre_post, NaN);
    end
    total_pre_offset = total_pre_offset + pad_pre_post;  % User padding contribution
    % Positions shift by PRE-padding amount ('both' adds pre first)
    trans_pos_grid = trans_pos_grid + pad_pre_post;
    focus_pos_grid = focus_pos_grid + pad_pre_post;
    if ~isempty(all_trans_pos_grid)
        all_trans_pos_grid = all_trans_pos_grid + pad_pre_post;
        all_focus_pos_grid = all_focus_pos_grid + pad_pre_post;
    end
end

% Legacy crop region: tissue far from CSF becomes water
if strcmp(crop_region, 'csf_expansion')
    [medium_masks] = preproc_crop_eCSF(parameters, medium_masks, segmentation, trans_pos_grid, focus_pos_grid);
end

% Unlabelled voxels (padding, resampling fill) are water, as in MEDIUM_SETUP,
% so they do not widen the crop
i_water = find(strcmp(fieldnames(parameters.medium_properties), 'water'));
medium_masks(medium_masks == 0) = i_water;

% Minimal fixed crop margin — PML is added outside the grid by k-Wave (PMLInside=false)
crop_margin = 1;
% Source spread of kWaveArray sources around each bowl (as ACOUSTIC_GRID_FOV,
% RESOLVE_ACOUSTIC_FOV_PARAMS): voxels beyond the bowl and behind its apex
SOURCE_RIM_VOX  = 4;
SOURCE_BACK_VOX = 8;
use_array = get_field(parameters, {'grid', 'use_kWaveArray'}, 1);
use_array = ~isempty(use_array) && logical(use_array(1));
src_lo = Inf(1, 3);
src_hi = -Inf(1, 3);

% Include transducer bowl geometry for all transducers (safe with padding).
% For multi-transducer setups, using only transducer(1) leaves the contralateral
% side over-extended: the CSF-expanded head tissue reaches the far scalp + 40 mm,
% while the opposite transducer bowl is never included in the crop mask.

% Use all_trans_pos_grid when provided (Nt×3), otherwise fall back to trans(1) only.
if ~isempty(all_trans_pos_grid)
    n_bowls = size(all_trans_pos_grid, 1);
else
    n_bowls = 1;
end

% === AUTO-PAD: every transducer, with its source spread, inside the volume ===
% The bowl masks below (TRANSDUCER_SETUP) only see the part of a bowl inside
% the volume, and kWaveArray drops source points outside the grid without a
% warning: a bowl that leaves the volume would radiate from part of its
% aperture only. Its full extent (TRANSDUCER_GRID_EXTENT) sets the padding,
% which also keeps its centre inside (makeBowl errors otherwise).
% This happens when head_pad_mm is insufficient for a given anatomy/placement.
ext_lo = Inf(1, 3);
ext_hi = -Inf(1, 3);
for i_t_chk = 1:n_bowls
    if ~isempty(all_trans_pos_grid)
        tp_c = all_trans_pos_grid(i_t_chk,:);
        fp_c = all_focus_pos_grid(i_t_chk,:);
    else
        tp_c = trans_pos_grid;
        fp_c = focus_pos_grid;
    end
    % the bowl itself; its source spread is padded below once the whole
    % bowl is in the mask (crop bounds, conditional pre-/post-padding)
    [b_lo, b_hi] = transducer_grid_extent(parameters.transducer(i_t_chk), tp_c, fp_c, ...
        parameters.grid.resolution_mm, parameters);
    ext_lo = min(ext_lo, min(b_lo, floor(tp_c)));
    ext_hi = max(ext_hi, max(b_hi, ceil(tp_c)));
end
cur_dims  = size(medium_masks);
need_pre  = max(0, ceil(1 - ext_lo));          % shortfall at low faces
need_post = max(0, ceil(ext_hi - cur_dims));   % shortfall at high faces
if any(need_pre > 0) || any(need_post > 0)
    need_pre_mm  = need_pre  * parameters.grid.resolution_mm;
    need_post_mm = need_post * parameters.grid.resolution_mm;
    warning(['preproc_crop_grid: transducer outside volume after head_pad_mm=%.1f mm. '  ...
             'Auto-adding [%d %d %d] vox pre / [%d %d %d] vox post to fit bowl. '                  ...
             '(%.1f / %.1f / %.1f mm pre; %.1f / %.1f / %.1f mm post). '                           ...
             'Consider increasing headmodel.head_pad_mm by ~%.0f mm.'], ...
            parameters.headmodel.head_pad_mm, ...
            need_pre(1), need_pre(2), need_pre(3), ...
            need_post(1), need_post(2), need_post(3), ...
            need_pre_mm(1), need_pre_mm(2), need_pre_mm(3), ...
            need_post_mm(1), need_post_mm(2), need_post_mm(3), ...
            max([need_pre_mm, need_post_mm]));
    if any(need_pre > 0)
        segmentation    = pad3_pre(segmentation,    need_pre, 0);
        medium_masks    = pad3_pre(medium_masks,    need_pre, i_water);
        bone_mask_img   = pad3_pre(bone_mask_img,   need_pre, 0);
        if ~isempty(pseudoCT_img)
            pseudoCT_img = pad3_pre(pseudoCT_img,   need_pre, NaN);
        end
        total_pre_offset    = total_pre_offset + need_pre;
        trans_pos_grid      = trans_pos_grid  + need_pre;
        focus_pos_grid      = focus_pos_grid  + need_pre;
        if ~isempty(all_trans_pos_grid)
            all_trans_pos_grid  = all_trans_pos_grid  + need_pre;
            all_focus_pos_grid  = all_focus_pos_grid  + need_pre;
        end
    end
    if any(need_post > 0)
        segmentation    = pad3_post(segmentation,    need_post, 0);
        medium_masks    = pad3_post(medium_masks,    need_post, i_water);
        bone_mask_img   = pad3_post(bone_mask_img,   need_post, 0);
        if ~isempty(pseudoCT_img)
            pseudoCT_img = pad3_post(pseudoCT_img,   need_post, NaN);
        end
    end
end
fprintf('[preproc_crop_grid] whole transducer inside the volume (extent [%d %d %d] to [%d %d %d] voxels)\n', ...
    ext_lo + need_pre, ext_hi + need_pre);
% === END AUTO-PAD ===

combinedmask = (medium_masks ~= i_water);
% Plane cuts along the head axes: the face and the neck are left out
cut_note = '';
brain_mm = get_field(parameters, {'headmodel', 'brain_margin_mm'}, 25);
base_mm  = get_field(parameters, {'headmodel', 'skull_base_margin_mm'}, []);
if isempty(brain_mm); brain_mm = NaN; end
if isempty(base_mm);  base_mm  = NaN; end
if strcmp(crop_region, 'skin') && ~isempty(head_axes_grid) && ~(isnan(brain_mm) && isnan(base_mm))
    if ~isempty(all_focus_pos_grid); foci = all_focus_pos_grid; else; foci = focus_pos_grid; end
    margins_mm = [brain_mm brain_mm base_mm; brain_mm brain_mm brain_mm];   % [low faces L P I; high faces R A S]
    [combinedmask, n_cut] = head_within_brain_margins(combinedmask, segmentation, head_axes_grid, foci, ...
        margins_mm / parameters.grid.resolution_mm);
    if n_cut > 0 && ~isnan(brain_mm) && ~isnan(base_mm)
        cut_note = sprintf([' Along the head axes the box ends %g mm beyond the grey matter and every focus, ' ...
            'and %g mm below the lowest grey matter (about the skull base), which leaves out the face and the neck.'], ...
            brain_mm, base_mm);
    elseif n_cut > 0 && ~isnan(brain_mm)
        cut_note = sprintf([' Along the head axes the box ends %g mm beyond the grey matter and every focus ' ...
            '(below the head it reaches the image edge), which leaves out the front of the face.'], brain_mm);
    elseif n_cut > 0
        cut_note = sprintf(' The box ends %g mm below the lowest grey matter (about the skull base), which leaves out the neck.', ...
            base_mm);
    end
end
for i_t = 1:n_bowls
    if ~isempty(all_trans_pos_grid)
        tp_i = all_trans_pos_grid(i_t,:);
        fp_i = all_focus_pos_grid(i_t,:);
    else
        tp_i = trans_pos_grid;
        fp_i = focus_pos_grid;
    end
    bowl_i = transducer_setup(parameters.transducer(i_t), tp_i, fp_i, ...
        size(segmentation), parameters.grid.resolution_mm, parameters);
    combinedmask = combinedmask | bowl_i;
    if use_array && any(bowl_i(:))
        % kWaveArray spreads each source point over neighbouring voxels
        % (band-limited interpolation): keep SOURCE_RIM_VOX beyond the bowl and
        % SOURCE_BACK_VOX behind its apex (trans_pos), as the partial-FOV crop does
        [bi, bj, bk] = ind2sub(size(bowl_i), find(bowl_i));
        b_lo = [min(bi) min(bj) min(bk)] - SOURCE_RIM_VOX;
        b_hi = [max(bi) max(bj) max(bk)] + SOURCE_RIM_VOX;
        axis_u = (fp_i - tp_i) / max(norm(fp_i - tp_i), eps);
        back = tp_i - SOURCE_BACK_VOX * axis_u;
        src_lo = min([src_lo; b_lo; floor(back)], [], 1);
        src_hi = max([src_hi; b_hi; ceil(back)], [], 1);
    end
end

% Compute crop bounds: head region and bowls (1-voxel margin), source spread
orig_dims = size(medium_masks);
[min_dims, max_dims] = get_crop_dims(double(combinedmask), crop_margin);
clear combinedmask;
min_dims = min(min_dims, src_lo);
max_dims = max(max_dims, src_hi);
new_grid_dims = max_dims - min_dims + 1;

% === CONDITIONAL PRE-PADDING if min_dims < 1 ===
if any(min_dims < 1)
    pad_amount = max(1 - min_dims, 0);   % index min_dims becomes 1
    segmentation  = pad3_pre(segmentation,  pad_amount, 0);
    medium_masks  = pad3_pre(medium_masks,  pad_amount, i_water);
    bone_mask_img = pad3_pre(bone_mask_img, pad_amount, 0);
    if ~isempty(pseudoCT_img)
        pseudoCT_img = pad3_pre(pseudoCT_img, pad_amount, NaN);
    end
    total_pre_offset = total_pre_offset + pad_amount;  % Add conditional padding
    min_dims = min_dims + pad_amount;
    max_dims = max_dims + pad_amount;
    new_grid_dims = max_dims - min_dims + 1;
    trans_pos_grid = trans_pos_grid + pad_amount;
    focus_pos_grid = focus_pos_grid + pad_amount;
end

% Optimize dimensions for FFT
if strcmp(char(get_field(parameters, {'grid', 'fft_sizing'}, 'joint')), 'joint')
    % grid and grid + 2*PML both small-prime; the PML that KWAVE_PML_SETTINGS
    % resolves for 'auto' is the one assumed here
    pml_cfg   = get_field(parameters, {'grid', 'pml_size'}, 'auto');
    pml_range = get_field(parameters, {'grid', 'pml_size_range'}, []);
    for d = 1:3
        if isnumeric(pml_cfg) && ~isempty(pml_cfg)
            pr = double(pml_cfg(min(d, numel(pml_cfg)))) * [1 1];
        else
            pr = pml_range;
        end
        new_grid_dims(d) = fft_grid_size(new_grid_dims(d), parameters.grid.max_expand, pr);
    end
else
    new_grid_dims(1) = find_min_factor(new_grid_dims(1), new_grid_dims(1) + parameters.grid.max_expand);
    new_grid_dims(2) = find_min_factor(new_grid_dims(2), new_grid_dims(2) + parameters.grid.max_expand);
    new_grid_dims(3) = find_min_factor(new_grid_dims(3), new_grid_dims(3) + parameters.grid.max_expand);
end
max_dims = min_dims + new_grid_dims - 1;

% === CONDITIONAL POST-PADDING if FFT expansion exceeds padding ===
if any(max_dims > size(medium_masks))
    pad_post_amount = max(0, max_dims - size(medium_masks));
    segmentation  = pad3_post(segmentation,  pad_post_amount, 0);
    medium_masks  = pad3_post(medium_masks,  pad_post_amount, i_water);
    bone_mask_img = pad3_post(bone_mask_img, pad_post_amount, 0);
    if ~isempty(pseudoCT_img)
        pseudoCT_img = pad3_post(pseudoCT_img, pad_post_amount, NaN);
    end
    fprintf('Post-padding applied: [%d %d %d] voxels\n', pad_post_amount);
end

% Apply final crop
medium_masks    = medium_masks(min_dims(1):max_dims(1), min_dims(2):max_dims(2), min_dims(3):max_dims(3));
segmentation_crop = segmentation(min_dims(1):max_dims(1), min_dims(2):max_dims(2), min_dims(3):max_dims(3));
bone_mask_crop  = bone_mask_img(min_dims(1):max_dims(1), min_dims(2):max_dims(2), min_dims(3):max_dims(3));
if ~isempty(pseudoCT_img)
    pseudoCT_crop = pseudoCT_img(min_dims(1):max_dims(1), min_dims(2):max_dims(2), min_dims(3):max_dims(3));
else
    pseudoCT_crop = [];
end

% Update parameters
parameters.grid.dims = size(medium_masks);

% Final positions in cropped grid coordinates
trans_pos_final = trans_pos_grid - min_dims + 1;
focus_pos_final = focus_pos_grid - min_dims + 1;

% === COMPLETE TRANSLATION MATRIX ===
% Maps: original_world → final_cropped_world
% Offset = total_pre_padding + crop_offset
translation_matrix = makehgtform('translate', total_pre_offset + (1-min_dims));

seg_qc('add', 'grid_crop', [], medium_masks, focus_pos_final, struct( ...
    'title', 'Grid crop', ...
    'description', sprintf(['Cropped from [%d %d %d] to [%d %d %d] voxels around the head and all ' ...
    'transducers (padding %g mm, then enlarged to FFT-efficient sizes).%s This is the medium the ' ...
    'simulation uses.'], orig_dims, parameters.grid.dims, parameters.headmodel.head_pad_mm, cut_note), ...
    'grid', seg_qc('grid_note', parameters, 'cropped'), 'label_space', 'medium'));

% Display summary
fprintf('Grid: [%dx%dx%d] → [%dx%dx%d]\n', orig_dims, parameters.grid.dims);
fprintf('  User padding: %.1fmm = [%d %d %d] voxels\n', ...
        parameters.headmodel.head_pad_mm, pad_pre_post);
fprintf('  Total pre-offset: [%d %d %d] voxels\n', total_pre_offset);
fprintf('  Crop bounds: min=[%d %d %d], max=[%d %d %d]\n', min_dims, max_dims);

end

function [keep, n_cut] = head_within_brain_margins(tissue, segmentation, axes_grid, foci, margins_vox)
% Tissue within planes along the head axes: per axis a (rows of axes_grid:
% R, A, S in grid voxels), from the lowest grey matter or focus minus
% margins_vox(1, a) to the highest plus margins_vox(2, a); NaN: no plane on
% that face. The lowest grey matter along S (cerebellum) lies at about the
% foramen magnum, so the inferior plane passes below the skull base. A
% segmentation without grey matter (a label map other than charm's) is not
% cut, with a warning. Computed slice by slice to keep memory at one slice.
    keep = tissue;
    n_cut = 0;
    gm = segmentation == getidx(charm_seg_labels(), 'gm');
    if ~any(gm(:))
        warning('PRESTUS:crop:noGreyMatter', ['The segmentation has no grey-matter label (%d), so the ' ...
            'grid is not cut at the face or below the skull base. Set headmodel.brain_margin_mm and ' ...
            'headmodel.skull_base_margin_mm to [] to skip the cuts without this warning.'], ...
            getidx(charm_seg_labels(), 'gm'));
        return
    end
    sz = size(tissue);
    [X, Y] = ndgrid(1:sz(1), 1:sz(2));
    lo = -Inf(1, 3); hi = Inf(1, 3);
    for a = 1:3
        if all(isnan(margins_vox(:, a))) || norm(axes_grid(a, :)) == 0; continue; end
        u = double(axes_grid(a, :)) / norm(axes_grid(a, :));
        s_xy = X * u(1) + Y * u(2);
        s_lo = Inf; s_hi = -Inf;
        for k = 1:sz(3)
            g = gm(:, :, k);
            if any(g(:))
                v = s_xy(g) + k * u(3);
                s_lo = min(s_lo, min(v)); s_hi = max(s_hi, max(v));
            end
        end
        if ~isempty(foci)
            f = double(foci) * u';
            s_lo = min([s_lo; f]); s_hi = max([s_hi; f]);
        end
        if ~isnan(margins_vox(1, a)); lo(a) = s_lo - margins_vox(1, a); end
        if ~isnan(margins_vox(2, a)); hi(a) = s_hi + margins_vox(2, a); end
    end
    U = axes_grid ./ max(vecnorm(axes_grid, 2, 2), eps);
    for k = 1:sz(3)
        inside = true(sz(1), sz(2));
        for a = 1:3
            if isinf(lo(a)) && isinf(hi(a)); continue; end
            v = X * U(a, 1) + Y * U(a, 2) + k * U(a, 3);
            inside = inside & v >= lo(a) & v <= hi(a);
        end
        n_cut = n_cut + nnz(tissue(:, :, k) & ~inside);
        keep(:, :, k) = tissue(:, :, k) & inside;
    end
end

function B = pad3_both(A, p, val)
new_sz = size(A) + 2*p;
B = fill_val(new_sz, val, class(A));
B(p(1)+1:end-p(1), p(2)+1:end-p(2), p(3)+1:end-p(3)) = A;
end

function B = pad3_pre(A, p, val)
new_sz = size(A) + p;
B = fill_val(new_sz, val, class(A));
B(p(1)+1:end, p(2)+1:end, p(3)+1:end) = A;
end

function B = pad3_post(A, p, val)
new_sz = size(A) + p;
B = fill_val(new_sz, val, class(A));
B(1:end-p(1), 1:end-p(2), 1:end-p(3)) = A;
end

function B = fill_val(sz, val, cls)
if isnan(val)
    B = NaN(sz, cls);
else
    B = repmat(cast(val, cls), sz);
end
end