function [medium_masks, segmentation_crop, bone_mask_crop, pseudoCT_crop, trans_pos_final, ...
    focus_pos_final, t1_image, t1_header, final_transformation_matrix, inv_final_transformation_matrix, ...
    transducer] = preproc_head(parameters)
% PREPROC_HEAD  Preprocess structural MRI for k-Wave simulation
%
% Combines SimNIBS segmentation, focal-axis alignment, and grid cropping
% to prepare tissue masks, bone images, and transducer/focus positions for
% k-Wave simulation. Produces diagnostic figures and saves intermediate
% outputs.
%
% Use as:
%   [medium_masks, segmentation_crop, bone_mask_crop, pseudoCT_crop, trans_pos_final, ...
%    focus_pos_final, t1_image, t1_header, final_transformation_matrix, ...
%    inv_final_transformation_matrix, transducer] = preproc_head(parameters)
%
% Input:
%   parameters - (1,1) simulation configuration struct
%
% Output:
%   medium_masks                    - [Nx x Ny x Nz] tissue medium label array
%   segmentation_crop               - [Nx x Ny x Nz] cropped tissue segmentation
%   bone_mask_crop                  - [Nx x Ny x Nz] cropped binary skull mask (always present)
%   pseudoCT_crop                   - [Nx x Ny x Nz] cropped Hounsfield-unit skull image
%                                     ([] when parameters.pct.enabled ~= 1)
%   trans_pos_final                 - [1x3] transducer position in final grid
%   focus_pos_final                 - [1x3] focus position in final grid
%   t1_image                        - [Nx x Ny x Nz] T1-weighted image
%   t1_header                       - NIfTI header struct
%   final_transformation_matrix     - [4x4] combined alignment + crop transform
%   inv_final_transformation_matrix - [4x4] inverse of final_transformation_matrix
%   transducer                      - parameters.transducer with configured
%                                     trans_pos/focus_pos carried into the
%                                     RAS+ T1 grid (unchanged if the T1 is RAS+)
%
% See also: PREPROC_ALIGN_TO_FOCAL_AXIS, HEAD_SMOOTH_AND_CROP, PREPROC_CROP_GRID

    arguments
        parameters (1,1) struct
    end

    %% CHECK INPUTS

    fprintf('[preproc_head] %s\n', 'Checking inputs for head preprocessing ...');
    
    % Define path to T1 image (user-specified)
    filename_t1 = fullfile(parameters.path.anat, sprintf(parameters.path.t1_pattern, parameters.subject_id));

    % Define path to segmentation results
    segmentation_folder = fullfile(parameters.path.seg, sprintf('m2m_sub-%03d', parameters.subject_id));
    filename_segmented = fullfile(segmentation_folder, 'final_tissues.nii.gz');

    % Define path to T1 image (simnibs; aligned with segmentation space)
    filename_t1_simnibs = fullfile(segmentation_folder, 'T1.nii.gz');

    % Validate existence of files
    files_to_check = {filename_t1, filename_segmented, filename_t1_simnibs};
    check_availability(files_to_check)

    fprintf('[preproc_head] ---- head preprocessing summary ----\n');
    fprintf('[preproc_head] subject_id      : %d\n', parameters.subject_id);
    fprintf('[preproc_head] T1 path         : %s\n', filename_t1);
    fprintf('[preproc_head] grid resolution : %.4g mm\n', parameters.grid.resolution_mm);
    fprintf('[preproc_head] ------------------------------------\n');

    %% Load planning, mask, and segmentation images + header information
    % Default: use T1 planning image from the segmentation directory
    % Experimental: use user-specified T1 planning image when position is based on localite

    fprintf('[preproc_head] %s\n', 'Loading images...');

    if isfield(parameters.placement,'localite') && isfield(parameters.placement.localite,'enabled') && parameters.placement.localite.enabled
        t1_image = niftiread(filename_t1);
        t1_header = niftiinfo(filename_t1);
    else
        t1_image = niftiread(filename_t1_simnibs);
        t1_header = niftiinfo(filename_t1_simnibs);
    end
    [t1_image, t1_header, t1_vox_map] = ensure_ras_plus(t1_image, t1_header);

    % Configured voxel positions refer to the T1 as stored on disk; carry
    % them into the reoriented grid that all transforms below start from.
    if ~isequal(t1_vox_map, eye(4))
        for ti = 1:numel(parameters.transducer)
            for fn = {'trans_pos', 'focus_pos'}
                if isfield(parameters.transducer(ti), fn{1}) && ...
                        numel(parameters.transducer(ti).(fn{1})) == 3
                    parameters.transducer(ti).(fn{1}) = affine_apply_pts( ...
                        parameters.transducer(ti).(fn{1})(:)', t1_vox_map);
                end
            end
        end
        fprintf('[preproc_head] %s\n', 'Reoriented configured transducer positions to the RAS+ T1 grid.');
    end
    transducer = parameters.transducer;

    if parameters.pct.enabled == 1
        % The CT the skull mapping reads (PCT_LOAD_CT): a measured CT
        % (path.ct_pattern) resampled to the segmentation grid, or the pseudo-CT
        % generated from the UTE image, each with its tissue labels.
        [pseudoCT_image, pseudoCT_header, tissues_mask_image, tissues_mask_header] = pct_load_ct(parameters);
        [pseudoCT_image, pseudoCT_header] = ensure_ras_plus(pseudoCT_image, pseudoCT_header);
        [tissues_mask_image, tissues_mask_header] = ensure_ras_plus(tissues_mask_image, tissues_mask_header);
        pseudoCT_image = pct_apply_limits(parameters, 'hu', pseudoCT_image);   % pct.limits.hu_*, before resampling
    else
        % Load traditional SimNIBS segmentation
        tissues_mask_image = niftiread(filename_segmented);
        tissues_mask_header = niftiinfo(filename_segmented);
        [tissues_mask_image, tissues_mask_header] = ensure_ras_plus(tissues_mask_image, tissues_mask_header);
    end

    %% Determine transducer position in T1 grid
    % based on configuration file [default] or localite neuronavigation data.
    % Note: localite coordinates refer to the planning T1 header, which may
    % differ from the SimNIBS segmentation T1.
    % [Multi-transducer] preprocessing is based on the first transducer only.

    if isfield(parameters.placement,'localite') && isfield(parameters.placement.localite,'enabled') && parameters.placement.localite.enabled

        % File mode (placement.localite.file) or automatic mode (ingested
        % markers under path.localite_post) — see neuronav_localite_pose.
        coord_matrix = neuronav_localite_pose(parameters);
        [trans_pos_grid, focus_pos_grid] = ...
            localite_matrix_to_positions(coord_matrix, t1_header, parameters);
    else
        trans_pos_grid = parameters.transducer(1).trans_pos;
        focus_pos_grid = parameters.transducer(1).focus_pos;
    end

    % ensure that dimensions of transducer in grid are sensible
    % transducer position should be [1 x 2/3]
    if size(trans_pos_grid, 1) > size(trans_pos_grid, 2)
        warn('Transducer may be incorrectly specified. Switching dimensions ...')
        trans_pos_grid = trans_pos_grid';
        focus_pos_grid = focus_pos_grid';
    end

    %% Rotate/rescale images to match the stimulation trajectory
    % grid.mode='focal_axis' (default): rotate so the mean beam axis of all
    %   transducers aligns with z (= transducer(1)'s axis for one transducer).
    % grid.mode='transducer_axis': rotate so transducer(1)'s focal axis aligns with z.
    % grid.mode='ras_plus': rescale only; volume stays in RAS+ orientation.

    grid_mode = 'focal_axis';
    if isfield(parameters, 'grid') && isfield(parameters.grid, 'mode')
        grid_mode = parameters.grid.mode;
    end

    switch grid_mode
        case 'ras_plus'
            fprintf('[preproc_head] %s\n', 'Rescaling images to grid resolution (RAS+ mode — no rotation) ...')
            preproc_fn = @preproc_rescale_only;
        case 'focal_axis'
            fprintf('[preproc_head] %s\n', 'Rotating images to mean focal axis and rescaling to grid resolution ...')
            preproc_fn = @preproc_align_to_mean_focal_axis;
        case 'principal_axis'
            error('PRESTUS:gridMode:removedPrincipalAxis', ...
                ['grid.mode=''principal_axis'' has been removed. Use grid.mode=''focal_axis'' ' ...
                 '(the default), which aligns z with the mean beam axis of all transducers.']);
        case 'transducer_axis'
            fprintf('[preproc_head] %s\n', 'Rotating images to focal axis of transducer(1) and rescaling to grid resolution ...')
            preproc_fn = @preproc_align_to_focal_axis;
        otherwise
            warn('Unrecognised grid.mode ''%s''; defaulting to focal_axis.', grid_mode);
            fprintf('[preproc_head] %s\n', 'Rotating images to mean focal axis and rescaling to grid resolution ...')
            preproc_fn = @preproc_align_to_mean_focal_axis;
    end

    % If the segmentation process was not successful, it will stop preprocessing
    assert(exist(filename_segmented,'file') > 0, ...
        'Head segmentation is not completed (%s does not exist), see logs in the log_hpc folder of path.seg and in %s folder',...
            filename_segmented, segmentation_folder)

    % Defines output file location and name.
    % Use io.preproc_affix when set (uncertainty pipeline stages 2–6 point
    % this at stage 1's cached files with affix ''), otherwise io.output_affix.
    if isfield(parameters.io, 'preproc_affix')
        preproc_affix = parameters.io.preproc_affix;
    else
        preproc_affix = parameters.io.output_affix;
    end

    % headmodel.reuse_across_placements: the smoothed head model is built once
    % per subject (unrotated) and only rotated and cropped for this placement
    use_shared = isfield(parameters, 'headmodel') && isfield(parameters.headmodel, 'reuse_across_placements') && ...
        logical(parameters.headmodel.reuse_across_placements);
    if use_shared && ~(isequal(size(t1_image, 1:3), size(tissues_mask_image, 1:3)) && ...
            max(abs(double(t1_header.PixelDimensions(1:3)) - double(tissues_mask_header.PixelDimensions(1:3)))) < 1e-4)
        warning('PRESTUS:headModel:t1Grid', ...
            ['headmodel.reuse_across_placements needs the planning T1 and the segmentation on one voxel ' ...
             'grid; building the head model for this placement instead.']);
        use_shared = false;
    end

    if use_shared && ~strcmp(grid_mode, 'ras_plus')
        warning('PRESTUS:headModel:rotated', ...
            ['headmodel.reuse_across_placements with grid.mode ''%s'': the shared head model is smoothed ' ...
             'before it is rotated to the beam, so its thin skull layers differ from per-placement ' ...
             'preprocessing (skull-layer Dice 0.80-0.90 at 1 mm on one head). grid.mode ''ras_plus'' ' ...
             'reproduces per-placement preprocessing exactly.'], grid_mode);
    end
    if use_shared
        filename_cropped_smoothed_skull_data = fullfile(parameters.io.dir_cache, ...
            sprintf('sub-%03d_%s_cropped_smoothed%s.mat', ...
            parameters.subject_id, parameters.simulation.medium, preproc_affix));
        if ~reuse_upstream_cache(filename_cropped_smoothed_skull_data, parameters, 'head') && ...
                confirm_overwriting(filename_cropped_smoothed_skull_data, parameters)
            seg_qc('begin', parameters);   % postprocessing records for the segmentation report
            qc_cleanup = onCleanup(@() seg_qc('end'));
            if parameters.pct.enabled == 1
                hm = head_model_load_or_build(parameters, tissues_mask_image, tissues_mask_header, ...
                    pseudoCT_image, pseudoCT_header);
            else
                hm = head_model_load_or_build(parameters, tissues_mask_image, tissues_mask_header);
            end
            log_timer('start', 'preproc_placement', parameters.io.dir_output);
            [medium_masks, segmentation_crop, bone_mask_crop, pseudoCT_crop, trans_pos_final, focus_pos_final, ...
                final_transformation_matrix, crop_translation_matrix] = ...
                head_model_place(parameters, hm, trans_pos_grid, focus_pos_grid, preproc_fn, grid_mode);
            clear hm
            inv_final_transformation_matrix = affine_inverse(final_transformation_matrix);
            save(filename_cropped_smoothed_skull_data, 'medium_masks', 'segmentation_crop', 'bone_mask_crop', ...
                'pseudoCT_crop', 'trans_pos_final', 'focus_pos_final', 'crop_translation_matrix', ...
                'final_transformation_matrix', 'inv_final_transformation_matrix')
            seg_qc('save', parameters);
            clear qc_cleanup
            log_timer('stop', 'preproc_placement');
        else
            fprintf('[preproc_head] %s\n', 'Loading the placed head model (file exists).')
            load(filename_cropped_smoothed_skull_data, 'medium_masks', 'segmentation_crop', 'bone_mask_crop', ...
                'pseudoCT_crop', 'trans_pos_final', 'focus_pos_final', 'final_transformation_matrix', ...
                'inv_final_transformation_matrix');
        end
    else
    filename_reoriented_scaled_data = fullfile(parameters.io.dir_cache, ...
        sprintf('sub-%03d_%s_rotated_scaled%s.mat', ...
        parameters.subject_id, parameters.simulation.medium, preproc_affix));

    if ~reuse_upstream_cache(filename_reoriented_scaled_data, parameters, 'head') && ...
            confirm_overwriting(filename_reoriented_scaled_data, parameters)

        log_timer('start','preproc_rotscale', parameters.io.dir_output);

        %% [Planning image] (rotation matrix will be established for planning image)

        % Note: This primarily serves plotting purposes.
        if t1_header.ImageSize(3) > 1
            % rescale the image to the desired grid resolution
            scale_factor_t1 = voxel_scale(t1_header, parameters.grid.resolution_mm);   % per axis: anisotropic voxels
            [t1_img_rr, trans_pos_rescaled, focus_pos_rescaled, ...
            scale_rotate_recenter_matrix, rotation_matrix, ~, ~, t1_rr_img_montage] = ...
                preproc_fn(...
                t1_image, ...
                t1_header, ...
                trans_pos_grid, ...
                focus_pos_grid, ...
                scale_factor_t1, ...
                parameters);

            % [DEBUG] visualize original and rotated planning image
            if debug_on(parameters, 'preproc', 'figures')
                h = figure;
                imshow(t1_rr_img_montage)
                title('Original (left) and rotated (right) planning image');
                debug_save_figure(parameters, 'preproc', h, ...
                    sprintf('sub-%03d_t1w_rotated_scaled%s', parameters.subject_id, parameters.io.output_affix), ...
                    'Planning T1: original (left) and rotated and rescaled to the grid (right)');
            end; clear t1_rr_img_montage;

        else
            warn('Currently no support for reorienting 2D planning image...');
        end
        
        %% [Tissue segmentation]

        scale_factor_seg = voxel_scale(tissues_mask_header, parameters.grid.resolution_mm);
        [segmented_img_rr, ~, ~, ...
            ~, ~, ~, ~, segm_img_montage] = ...
            preproc_fn(...
            tissues_mask_image, ...
            tissues_mask_header, ...
            trans_pos_grid, ...
            focus_pos_grid, ...
            scale_factor_seg, ...
            parameters);
        
        % [DEBUG] visualize original and rotated segmentation image
        if debug_on(parameters, 'preproc', 'figures')
            h = figure;
            imshow(segm_img_montage)
            title('Original (left) and rotated (right) tissue segmentation');
            debug_save_figure(parameters, 'preproc', h, ...
                sprintf('sub-%03d_segmented_rotated_scaled%s', parameters.subject_id, parameters.io.output_affix), ...
                'Segmentation: original (left) and rotated and rescaled to the grid (right)');
        end;  clear segm_img_montage;
        
        %% [bone mask and pseudoCT]

        % Binary skull mask: the segmentation's skull labels, its own bone labels
        % (pct.bone_source 'segmentation_bone') or a bone mask file ('mask'; PCT_LOAD_BONE_MASK)
        bone_img = pct_load_bone_mask(parameters, tissues_mask_image, tissues_mask_header);
        [bone_mask_img_rr, ~, ~, ~, ~, ~, ~, bone_mask_montage] = ...
            preproc_fn(...
            bone_img, ...
            tissues_mask_header, ...
            trans_pos_grid, ...
            focus_pos_grid, ...
            voxel_scale(tissues_mask_header, parameters.grid.resolution_mm), ...
            parameters);
        clear bone_img;

        % pseudoCT (HU values) is only available in the pCT pipeline variant.
        if parameters.pct.enabled == 1
            p_ct = parameters;                  % the CT is resampled with pct.interpolation
            p_ct.interpolation_override = char(get_field(parameters, {'pct', 'interpolation'}, 'linear'));
            p_ct.fill_value_override = NaN;     % outside the CT's field of view: unknown to the HU rules
            [pseudoCT_img_rr, ~, ~, ~, ~, ~, ~, pseudoCT_montage] = ...
                preproc_fn(...
                pseudoCT_image, ...
                pseudoCT_header, ...
                trans_pos_grid, ...
                focus_pos_grid, ...
                voxel_scale(pseudoCT_header, parameters.grid.resolution_mm), ...
                p_ct);
            clear p_ct
            % again on the grid: cubic and spline interpolation overshoot at bone edges
            pseudoCT_img_rr = pct_apply_limits(parameters, 'hu', pseudoCT_img_rr);
        else
            pseudoCT_img_rr = [];
        end

        % [DEBUG] visualize original and rotated bone mask
        if debug_on(parameters, 'preproc', 'figures')
            h = figure;
            imshow(bone_mask_montage)
            title('Original (left) and rotated (right) bone mask');
            debug_save_figure(parameters, 'preproc', h, ...
                sprintf('sub-%03d_rotated_scaled_orig%s', parameters.subject_id, parameters.io.output_affix), ...
                'Bone mask: original (left) and rotated and rescaled to the grid (right)');
            if parameters.pct.enabled == 1
                h = figure;
                imshow(pseudoCT_montage)
                title('Original (left) and rotated (right) pseudoCT');
                debug_save_figure(parameters, 'preproc', h, ...
                    sprintf('sub-%03d_rotated_scaled_pseudoCT%s', parameters.subject_id, parameters.io.output_affix), ...
                    'CT: original (left) and rotated and rescaled to the grid (right)');
            end
        end; clear bone_mask_montage pseudoCT_montage;

        % x/y equality check omitted: holds only in transducer_axis mode where
        % the focal axis is aligned with z. In ras_plus mode trans and focus
        % differ in all three coordinates.

        % Save rotated and rescaled data.
        % The transformation matrices are always saved — they are small and
        % needed for any downstream use of this checkpoint file.
        % The large image volumes (t1_img_rr, segmented_img_rr, bone_img_rr)
        % are only needed as inputs to the smoothing/cropping step (file 2).
        % Once file 2 exists they are never used again, so we omit them from
        % the checkpoint to save disk space.
        filename_cropped_smoothed_skull_data_check = fullfile(parameters.io.dir_cache, ...
            sprintf('sub-%03d_%s_cropped_smoothed%s.mat',...
            parameters.subject_id, parameters.simulation.medium, preproc_affix));
        if ~isfile(filename_cropped_smoothed_skull_data_check)
            % File 2 does not yet exist — include volumes so the next block
            % can load them if this session is interrupted and restarted.
            save(filename_reoriented_scaled_data, ...
                't1_img_rr', ...
                'segmented_img_rr', ...
                'bone_mask_img_rr', ...
                'pseudoCT_img_rr', ...
                'trans_pos_rescaled', ...
                'focus_pos_rescaled', ...
                'scale_rotate_recenter_matrix', ...
                'rotation_matrix');
        else
            % File 2 already exists — volumes are no longer needed; save
            % only the small transformation matrices.
            save(filename_reoriented_scaled_data, ...
                'trans_pos_rescaled', ...
                'focus_pos_rescaled', ...
                'scale_rotate_recenter_matrix', ...
                'rotation_matrix');
        end
        log_timer('stop','preproc_rotscale');
    else
        fprintf('[preproc_head] %s\n', 'Skipping reorientation; the file already exists. Loading it instead.');
        % Only load the large volumes if file 2 does not yet exist —
        % they are only needed as inputs to the smoothing/cropping step.
        filename_cropped_smoothed_skull_data_check = fullfile(parameters.io.dir_cache, ...
            sprintf('sub-%03d_%s_cropped_smoothed%s.mat',...
            parameters.subject_id, parameters.simulation.medium, preproc_affix));
        cropped_exists = isfile(filename_cropped_smoothed_skull_data_check);
        if ~cropped_exists
            load(filename_reoriented_scaled_data);   % includes volumes + matrices
            % Backward compat: old caches stored bone_img_rr as the dual-purpose variable.
            if exist('bone_img_rr', 'var') && ~exist('bone_mask_img_rr', 'var')
                if parameters.pct.enabled == 1
                    error('prestus:preproc:oldCacheFormat', ...
                        ['Cache %s uses the old bone_img_rr format (pseudoCT and bone mask ' ...
                         'were combined). Delete it to regenerate with separated variables.'], ...
                        filename_reoriented_scaled_data);
                else
                    bone_mask_img_rr = bone_img_rr;
                    pseudoCT_img_rr  = [];
                    clear bone_img_rr;
                end
            end
        else
            load(filename_reoriented_scaled_data, ...
                'trans_pos_rescaled', 'focus_pos_rescaled', ...
                'scale_rotate_recenter_matrix', 'rotation_matrix');
        end
    end

    % volumes_available tracks whether t1_img_rr / segmented_img_rr /
    % bone_img_rr are in the workspace (they are omitted on load when
    % cropped_smoothed.mat already exists).
    volumes_available = exist('t1_img_rr', 'var');

    %% [DEBUG] Plot the skin & skull from the segmented image and an overlay for comparison

    if debug_on(parameters, 'preproc', 'figures') && volumes_available
        % Create a T1 slice for comparison to SimNIBS segmented data
        t1_slice = repmat(mat2gray(squeeze(t1_img_rr(:,trans_pos_rescaled(2),:))), [1 1 3]);
        % Create slices of segmented SimNIBS data
        % Segmentation labels can be different for the pseudoCT mask. See pct_create_pseudoCT.sh.
        skullidx = getidx(parameters.layers,'skull'); % Includes all "skull_" segmentations
        skinidx = getidx(parameters.layers,'skin');
        % Unsmoothed skull & skin masks
        skull_mask_unsmoothed = ismember(segmented_img_rr,skullidx);
        skin_mask_unsmoothed = ismember(segmented_img_rr,skinidx);
        skin_slice = squeeze(skin_mask_unsmoothed(:,trans_pos_rescaled(2),:));
        skull_slice = squeeze(skull_mask_unsmoothed(:,trans_pos_rescaled(2),:));
        skin_skull_img = cat(3, zeros(size(skull_slice)), skin_slice, skull_slice); % Skull is blue; skin is green.

        h = figure;
        montage(cat(4,t1_slice*255 ,skin_skull_img*255 ,...
            imfuse(mat2gray(t1_slice), skin_skull_img,'blend')) ,'size',[1 NaN]);
        title('T1 and SimNIBS skin (green) and skull (blue) masks');
        debug_save_figure(parameters, 'preproc', h, ...
            sprintf('sub-%03d_t1w_skin_skull%s', parameters.subject_id, parameters.io.output_affix), ...
            'T1, SimNIBS skin (green) and skull (blue) masks, and their overlay, transducer y-slice');

        clear t1_slice skullidx skinidx skull_mask_unsmoothed skin_mask_unsmoothed skin_slice skull_slice skin_skull_img;
    end
    
    %% SEG-> MEDIUM, SMOOTH & CROP LAYERED
    % see HEAD_SMOOTH_AND_CROP
    
    fprintf('[preproc_head] %s\n', 'Creating layered medium by smoothing and cropping the head segmentation...')

    % Defines output file location and name
    filename_cropped_smoothed_skull_data = fullfile(parameters.io.dir_cache, ...
        sprintf('sub-%03d_%s_cropped_smoothed%s.mat',...
        parameters.subject_id, parameters.simulation.medium, preproc_affix));
    
   if ~reuse_upstream_cache(filename_cropped_smoothed_skull_data, parameters, 'head') && ...
            confirm_overwriting(filename_cropped_smoothed_skull_data, parameters)
        log_timer('start','preproc_skullsmooth', parameters.io.dir_output);
        seg_qc('begin', parameters);   % postprocessing records for the segmentation report
        qc_cleanup = onCleanup(@() seg_qc('end'));

        % Transform all transducer positions to the rotated/rescaled grid space so
        % preproc_crop_grid can include every transducer bowl in the crop mask.
        n_trans = numel(parameters.transducer);
        all_trans_pos_rescaled = zeros(n_trans, 3);
        all_focus_pos_rescaled = zeros(n_trans, 3);
        all_trans_pos_rescaled(1,:) = trans_pos_rescaled;
        all_focus_pos_rescaled(1,:) = focus_pos_rescaled;
        for ti = 2:n_trans
            tp = parameters.transducer(ti).trans_pos(:)';
            fp = parameters.transducer(ti).focus_pos(:)';
            all_trans_pos_rescaled(ti,:) = round(affine_apply_pts(tp, scale_rotate_recenter_matrix));
            all_focus_pos_rescaled(ti,:) = round(affine_apply_pts(fp, scale_rotate_recenter_matrix));
        end

        % postprocess skull segmentation
        [medium_masks, segmentation_crop, bone_mask_crop, pseudoCT_crop, trans_pos_final, focus_pos_final, crop_translation_matrix] = ...
            head_smooth_and_crop(...
            parameters, segmented_img_rr, bone_mask_img_rr, trans_pos_rescaled, focus_pos_rescaled, pseudoCT_img_rr, ...
            all_trans_pos_rescaled, all_focus_pos_rescaled, scale_rotate_recenter_matrix(1:3, 1:3));   % rows: RAS+ T1 axes in grid voxels

        % Combine transformations from focal axis alignment with crop
        final_transformation_matrix = scale_rotate_recenter_matrix*crop_translation_matrix';
        inv_final_transformation_matrix = affine_inverse(final_transformation_matrix);

        % Diagnostic NIfTIs: medium_masks, segmentation, and skull_mask
        % back-projected to T1 space. Written to io.dir_debug_preproc only
        % with debug volumes on (DEBUG_ON) — not intended as pipeline outputs.
        if debug_on(parameters, 'preproc', 'volumes')
            % save medium mask
            orig_hdr = t1_header; % header is based on original T1w (always present)
            orig_hdr.Datatype = 'single';
            segmented_file = fullfile(parameters.io.dir_debug_preproc,...
                sprintf('sub-%03d_medium_masks_final', parameters.subject_id));
            plotdata = single(affine_resample_3d(uint8(medium_masks), inv_final_transformation_matrix, ...
                orig_hdr.ImageSize, 'nearest', 0));
            if ~isfile(segmented_file)
                try
                    niftiwrite(plotdata, segmented_file, orig_hdr, 'Compressed',true);
                    debug_register(parameters, 'preproc', segmented_file, 'Medium masks back-projected to T1 space', 'volume');
                catch ME
                    warn(ME)
                end
            end
            clear segmented_file plotdata orig_hdr;
    
            % save segmentation skull mask/pseudoCT
            orig_hdr = t1_header; % header is based on original T1w (always present)
            orig_hdr.Datatype = 'single';
            segmentation_file = fullfile(parameters.io.dir_debug_preproc,...
                sprintf('sub-%03d_segmentation_final', parameters.subject_id));
            plotdata = single(affine_resample_3d(uint8(segmentation_crop), inv_final_transformation_matrix, ...
                orig_hdr.ImageSize, 'nearest', 0));
            if ~isfile(segmentation_file)
                try
                    niftiwrite(plotdata, segmentation_file, orig_hdr, 'Compressed',true);
                    debug_register(parameters, 'preproc', segmentation_file, 'Segmentation (cropped) back-projected to T1 space', 'volume');
                catch ME
                    warn(ME)
                end
            end
            clear segmentation_file plotdata orig_hdr;

            % save binary skull mask
            orig_hdr = t1_header; % header is based on original T1w (always present)
            orig_hdr.Datatype = 'double';
            skull_mask_file = fullfile(parameters.io.dir_debug_preproc,...
                sprintf('sub-%03d_skull_mask_final', parameters.subject_id));
            plotdata = double(affine_resample_3d(bone_mask_crop, inv_final_transformation_matrix, ...
                orig_hdr.ImageSize, 'nearest', 0));
            if ~isfile(skull_mask_file)
                try
                    niftiwrite(plotdata, skull_mask_file, orig_hdr, 'Compressed',true);
                    debug_register(parameters, 'preproc', skull_mask_file, 'Binary skull mask back-projected to T1 space', 'volume');
                catch ME
                    warn(ME)
                end
            end
            clear skull_mask_file plotdata;

            % save pseudoCT (if available)
            if ~isempty(pseudoCT_crop)
                orig_hdr.Datatype = 'single';
                pseudoCT_file = fullfile(parameters.io.dir_debug_preproc,...
                    sprintf('sub-%03d_pseudoCT_final', parameters.subject_id));
                plotdata = single(affine_resample_3d(pseudoCT_crop, inv_final_transformation_matrix, ...
                    orig_hdr.ImageSize, 'nearest', 0));
                if ~isfile(pseudoCT_file)
                    try
                        niftiwrite(plotdata, pseudoCT_file, orig_hdr, 'Compressed',true);
                        debug_register(parameters, 'preproc', pseudoCT_file, 'CT (cropped) back-projected to T1 space', 'volume');
                    catch ME
                        warn(ME)
                    end
                end
                clear pseudoCT_file plotdata;
            end
            clear orig_hdr;
        end

        % save cropped and smoothed skull data
        save(filename_cropped_smoothed_skull_data, ...
            'medium_masks', ...
            'segmentation_crop', ...
            'bone_mask_crop', ...
            'pseudoCT_crop', ...
            'trans_pos_final', ...
            'focus_pos_final', ...
            'crop_translation_matrix',...
            'final_transformation_matrix',...
            'inv_final_transformation_matrix')
        seg_qc('save', parameters);
        clear qc_cleanup
        log_timer('stop','preproc_skullsmooth');
    else
        fprintf('[preproc_head] %s\n', 'Skipping head smoothing and cropping, the file already exists, loading it instead.')
        load(filename_cropped_smoothed_skull_data);
        % Backward compat: old caches used bone_crop for the dual-purpose variable.
        if exist('bone_crop', 'var') && ~exist('bone_mask_crop', 'var')
            if parameters.pct.enabled == 1
                error('prestus:preproc:oldCacheFormat', ...
                    ['Cache %s uses the old bone_crop format (pseudoCT and bone mask were ' ...
                     'combined). Delete it to regenerate with separated variables.'], ...
                    filename_cropped_smoothed_skull_data);
            else
                bone_mask_crop = bone_crop;
                pseudoCT_crop  = [];
                clear bone_crop;
            end
        end
    end
    
    end

    %% Sanity-check transformations

    % Check that transformations are correct by inverting locations and comparing them to the original 
    % If the transformation cannot be correctly inverted, this will be displayed
    % If the inverse transformation is off by > 1 voxel, the script exits

    backtransf_coordinates = round(affine_apply_pts([trans_pos_final; focus_pos_final], inv_final_transformation_matrix));
    diff_voxels = abs(backtransf_coordinates - [trans_pos_grid; focus_pos_grid]);
    
    if any(diff_voxels(:) > 1)
        warn('Backtransformed positions exceed 1-voxel tolerance.');
        fprintf('[preproc_head] %s\n', 'Original coordinates:'); disp([trans_pos_grid; focus_pos_grid]);
        fprintf('[preproc_head] %s\n', 'Final local:'); disp([trans_pos_final; focus_pos_final]);
        fprintf('[preproc_head] %s\n', 'Backtransformed:'); disp(backtransf_coordinates);
        fprintf('[preproc_head] %s\n', 'Voxel differences:'); disp(diff_voxels);
        error('Coordinate mismatch >1 voxel/dim—check cropping/padding.');
    elseif any(diff_voxels(:) > 0)
        warn('Minor backtransform offset (≤1 voxel): %s', mat2str(diff_voxels));
    end

    %% Plot placement of up to 2 Transducers

    % Update the parameters (for plotting below only)  
    parameters.grid.dims = size(medium_masks);

    max_plots = min(2, numel(parameters.transducer));
    if numel(parameters.transducer) > max_plots
        warn('More than two transducers defined; only the first 2 will be shown in debug plots');
    end
    for ti = 1:max_plots            
        if ti == 1
            % canonical pair already used to define the transform
            tpos_t1 = trans_pos_grid;
            fpos_t1 = focus_pos_grid;
            tpos_sim = trans_pos_final;
            fpos_sim = focus_pos_final;
        else % ti == 2
            tr = parameters.transducer(ti);
            
            % T1-grid positions
            tpos_t1 = tr.trans_pos(:).';
            fpos_t1 = tr.focus_pos(:).';
    
            % map to simulation grid using the same global transform
            pts_sim = round(affine_apply_pts([tpos_t1; fpos_t1], final_transformation_matrix)); % 2×3
            tpos_sim = pts_sim(1,:);
            fpos_sim = pts_sim(2,:);
        end

        if debug_on(parameters, 'preproc', 'figures')
            % [DEBUG] Plot brain segmentation
            [seg_with_trans_img, ~] = plot_t1_with_transducer(...
                medium_masks, parameters.grid.resolution_mm, tpos_sim, fpos_sim, parameters);

            h = figure;
            imshow(seg_with_trans_img);
            title('Segmentation with transducer');
            seg_trans_suffix = trans_suffix(ti, max_plots);
            debug_save_figure(parameters, 'preproc', h, ...
                sprintf('sub-%03d_%s_segmented_brain_final%s%s',...
                parameters.subject_id, parameters.simulation.medium, seg_trans_suffix, parameters.io.output_affix), ...
                sprintf('Final medium mask with transducer%s', seg_trans_suffix));
        end

        % Plot positioning of transducer on segmentation
        tnn_suffix = trans_suffix(ti, numel(parameters.transducer));
        output_plot_filename = fullfile(parameters.io.dir_img, ...
            sprintf('sub-%03d_positioning%s%s.png', ...
            parameters.subject_id, parameters.io.output_affix, tnn_suffix));

        % Subplot 1: Original segmentation with initial transducer and focus positions
        % Subplot 2: Original segmentation with slice cap applied
        % Subplot 3: Final segmentation with updated transducer and focus positions
        try
            show_positioning_plots(...
                tissues_mask_image, ...
                tissues_mask_header.PixelDimensions(1), ...
                tpos_t1, ...
                fpos_t1, ...
                medium_masks, ...
                tpos_sim, ...
                fpos_sim, ...
                parameters, ...
                output_plot_filename);
        catch ME_plot
            warning('preproc_head:plotFailed', ...
                'show_positioning_plots failed for transducer %d — skipping plot.\n  %s: %s', ...
                ti, ME_plot.identifier, ME_plot.message);
        end
    end

end