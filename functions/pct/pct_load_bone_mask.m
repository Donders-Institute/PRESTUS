function [bone, bone_file] = pct_load_bone_mask(parameters, tissues_mask_image, tissues_mask_header)
% PCT_LOAD_BONE_MASK  The bone mask the skull is built from, on the segmentation grid
%
% pct.bone_source selects the bone mask that PREPROC_HEAD and
% HEAD_MODEL_LOAD_OR_BUILD carry onto the simulation grid:
%   - 'segmentation' and 'hu': the segmentation's skull labels
%     (charm_seg_labels().bonemask); with 'hu', SKULL_FROM_HU replaces it on
%     the simulation grid
%   - 'segmentation_bone': the segmentation's own bone labels (charm compact
%     and spongy bone, read from path.seg/m2m_sub-*/final_tissues.nii.gz),
%     without the one-voxel dilation of the (pseudo-)CT tissue mask
%     (PCT_TISSUES_MASK, pct_create_pseudoCT.sh). The same for a pseudo-CT and
%     a measured CT; SKULL_RECONCILE makes it the skull layer and raises its
%     HU below pct.bone_hu_threshold to it
%   - 'mask': a bone mask from a file (path.bone_mask_pattern), for instance
%     the bone of another planning tool. Nonzero voxels are bone. It is
%     resampled (nearest neighbour) onto the segmentation grid through both
%     images' world (RAS mm) affines, so it must be co-registered to the
%     subject's T1w; voxels outside it are not bone. SKULL_RECONCILE makes it
%     the skull layer on the simulation grid.
%
% Use as:
%   [bone, bone_file] = pct_load_bone_mask(parameters, tissues_mask_image, tissues_mask_header)
%
% Input:
%   parameters          - PRESTUS parameters (pct.bone_source, path.bone_mask_pattern,
%                         path.anat, subject_id)
%   tissues_mask_image  - segmentation labels (as given to PREPROC_HEAD)
%   tissues_mask_header - its NIfTI header (after ENSURE_RAS_PLUS)
%
% Output:
%   bone      - logical bone mask on the segmentation grid
%   bone_file - the file read ('' for the skull label of the tissue mask)
%
% See also: PCT_BONE_MASK_FILE, SKULL_RECONCILE, PCT_LOAD_CT

arguments
    parameters          (1,1) struct
    tissues_mask_image
    tissues_mask_header (1,1) struct
end

    bone_file = '';
    source = skull_bone_source(parameters);
    switch source
        case 'mask'
            bone_file = pct_bone_mask_file(parameters);
            hdr = niftiinfo(bone_file);
            [img, hdr] = ensure_ras_plus(niftiread(bone_file), hdr);
        case 'segmentation_bone'
            bone_file = fullfile(char(parameters.path.seg), sprintf('m2m_sub-%03d', parameters.subject_id), ...
                'final_tissues.nii.gz');
            if ~isfile(bone_file)
                error('PRESTUS:pct:noSegmentation', 'pct.bone_source ''segmentation_bone'' needs the segmentation: %s not found.', bone_file);
            end
            hdr = niftiinfo(bone_file);
            [img, hdr] = ensure_ras_plus(niftiread(bone_file), hdr);
            lab = charm_seg_labels();
            img = ismember(img, [lab.skull, lab.skull_cortical, lab.skull_trabecular]);
        otherwise
            bone = ismember(tissues_mask_image, charm_seg_labels().bonemask);
            return
    end
    % 1-based mask voxel -> world -> 1-based segmentation voxel, row-vector
    % convention ([vox0 1] * T = [ras 1]) as AFFINE_RESAMPLE_3D expects
    to0 = eye(4); to0(4, 1:3) = -1;
    to1 = eye(4); to1(4, 1:3) =  1;
    M = to0 * hdr.Transform.T / tissues_mask_header.Transform.T * to1;
    bone = affine_resample_3d(double(img ~= 0), M, size(tissues_mask_image, 1:3), 'nearest', 0) > 0.5;

    seg = ismember(tissues_mask_image, charm_seg_labels().bonemask);
    fprintf('[pct_load_bone_mask] %s: %d bone voxels on the segmentation grid; %d in the segmentation skull (%d)\n', ...
        bone_file, nnz(bone), nnz(bone & seg), nnz(seg));
    if ~any(bone(:))
        error('PRESTUS:pct:emptyBoneMask', 'The bone mask %s has no voxel on the segmentation grid.', bone_file);
    end
end
