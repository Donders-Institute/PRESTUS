function [SKULL_BALLON] = skull_rubber_wrap(parameters, BW, medium_masks, segmented_img)
% SKULL_RUBBER_WRAP  Fill local holes in the skull layer using a balloon inflation approach
%
% Iteratively inflates a balloon from the skin surface inward to fill gaps
% in the binary skull mask, producing a watertight skull layer for
% simulation. Saves the result as a NIfTI file.
%
% Use as:
%   SKULL_BALLON = skull_rubber_wrap(parameters, BW, medium_masks, segmented_img)
%
% Input:
%   parameters    - (1,1) simulation configuration struct
%   BW            - [Nx x Ny x Nz] binary skull mask
%   medium_masks  - [Nx x Ny x Nz] medium label array
%   segmented_img - [Nx x Ny x Nz] SimNIBS tissue label volume
%
% Output:
%   SKULL_BALLON - [Nx x Ny x Nz] filled binary skull mask
%
% See also: SKULL_FILL_HOLES, PCT_SKULLEXPAND

    disp('Using rubber wrap to fill potential local holes in skull layer...')

    % ==============================================================================
    % Nifti info (to save new niftis)
    % ==============================================================================
    
    % Load the T1w input image as a reference
    info = niftiinfo(fullfile(parameters.path.seg, parameters.path.t1_pattern));

    % ==============================================================================
    % CLEAN SKULL MASK
    % ==============================================================================
    
    % Keep the largest connected skull component
    
    sz = size(BW);
    CC = bwconncomp_3d(BW, 26);
    if CC.NumObjects == 0, error("Skull mask is empty."); end
    sizes = cellfun(@numel, CC.PixelIdxList);
    [~, iBig] = max(sizes);
    BW1 = false(sz);
    BW1(CC.PixelIdxList{iBig}) = true;

    % ==============================================================================
    % RUBBER WRAP AROUND SKULL = BALLOON MASK
    % ==============================================================================

    %% --- Rubber wrap parameters ---

    if isfield(parameters.headmodel, 'skull_wrap_radius') && ~isempty(parameters.headmodel.skull_wrap_radius)
        wrapRadius = parameters.headmodel.skull_wrap_radius;
    else
        wrapRadius = 10; % skull rubber wrap radius [grid voxels];
    end

    % The balloon (wrap) mask is built further down, only where it can change
    % the result (RUBBER_WRAP_BALLOON).

    %% Manage layered head tissues

    % Note: the final_tissue outputs are more fine-grained than the layered masks inside of PRESTUS.
    % Currently, we use the latter.

    T = medium_masks;

    if ~isequal(sz, size(T))
        error("Size mismatch: balloon %s vs tissues %s", mat2str(sz), mat2str(size(T)));
    end

    tissues_available = fieldnames(parameters.layers);
    medium_labels = fieldnames(parameters.medium_properties);

    if ismember(tissues_available, 'brain')
        BRAIN_LABEL   = find(strcmp(medium_labels, 'brain'));
        BRAIN = (T == BRAIN_LABEL);
    else
        BRAIN = zeros(size(T));
    end
    
    if ismember(tissues_available, 'brain')
        SKIN_LABEL = find(strcmp(medium_labels, 'skin'));
        SKIN = (T == SKIN_LABEL);
    else
        SKIN = zeros(size(T));
    end

    %% "Touch" masks: balloon voxel touches BRAIN if it lies within 1-voxel dilation of BRAIN

    touchRadius = 1;   % voxels: 1 = immediate neighbors (26-neighborhood)

    r_int = ceil(touchRadius);
    [kx,ky,kz] = ndgrid(-r_int:r_int, -r_int:r_int, -r_int:r_int);
    se = (kx.^2 + ky.^2 + kz.^2) <= touchRadius^2;

    GM_touch_region   = convn(logical(BRAIN), se, 'same') > 0;
    SKIN_touch_region = convn(logical(SKIN),  se, 'same') > 0;

    % Keep balloon voxels that touch BOTH. The balloon is costly (a closing with
    % a wrapRadius sphere, a flood fill, and a component search, several minutes
    % on a 0.5 mm grid) and only enters here, so it is built only when some voxel
    % touches both. In v0.6.1 the tissue checks above leave BRAIN and SKIN empty
    % for any layered head, so this is skipped and the result is unchanged.
    touch_both = GM_touch_region & SKIN_touch_region;
    if any(touch_both(:)) || parameters.simulation.debug == 1
        BW = rubber_wrap_balloon(parameters, BW1, wrapRadius, sz);
        B_touch_both = BW & touch_both;
    else
        B_touch_both = false(sz);
    end

    % Remove overlap with BRAIN from the remaining mask
    B_out = B_touch_both & ~BRAIN;

    %% Include CSF voxels at the SKIN interface (strict 6-neigh), near B_out

    % Here, we refer to the more detailed segmentation
    CSF_LABEL = charm_seg_labels().csf;
    CSF  = (ismember(segmented_img, CSF_LABEL));

    % --- Strict 6-neighborhood kernel (faces only) ---
    K6 = zeros(3,3,3,'logical');
    K6(2,2,2) = true;
    K6(1,2,2) = true; K6(3,2,2) = true;
    K6(2,1,2) = true; K6(2,3,2) = true;
    K6(2,2,1) = true; K6(2,2,3) = true;

    % SKIN dilated by 6-neighborhood => voxels face-adjacent to SKIN
    SKIN_touch_region_6 = convn(single(SKIN), single(K6), 'same') > 0;

    % CSF voxels that touch SKIN (faces only)
    CSF_touch_SKIN_6 = CSF & SKIN_touch_region_6;

    % --- Restrict to CSF voxels near existing balloon mask ---
    nearRadius = 2;                 % 1–2 suggested
    r_int = ceil(nearRadius);
    [kx,ky,kz] = ndgrid(-r_int:r_int, -r_int:r_int, -r_int:r_int);
    seNear = (kx.^2 + ky.^2 + kz.^2) <= nearRadius^2;
    nearBalloon = convn(logical(B_out), seNear, 'same') > 0;

    CSF_touch_SKIN_6_near = CSF_touch_SKIN_6 & nearBalloon;

    % fprintf("CSF voxels touching SKIN (6-neigh): %d\n", nnz(CSF_touch_SKIN_6));
    % fprintf("...of those, near existing B_out (r=%d): %d\n", nearRadius, nnz(CSF_touch_SKIN_6_near));

    % --- Add MEN interface voxels to balloon mask ---
    B_out2 = B_out | CSF_touch_SKIN_6_near;

    % Keep your original constraint: no BRAIN overlap
    B_out2 = B_out2 & ~BRAIN;

    B_out = BW1 | B_out2;

    %% Fill along Z where there is skull in front AND behind (same Y,X)

    B0 = (B_out ~= 0);   % canonical logical

    BWm1 = circshift(B0, [0 0  1]);
    BWp1 = circshift(B0, [0 0 -1]);

    BWm1(:,:,1)   = false;
    BWp1(:,:,end) = false;

    %% Collect final outputs

    SKULL = BW1;
    BALLOON = B0 & ~SKULL;      % balloon-approach voxels
    ZADDED = ~B0 & BWm1 & BWp1;
    SKULL_BALLON = B0 | ZADDED;   % final filled ballon mask (logical)

    %% [DEBUG] Save as .nii.gz

    if parameters.simulation.debug == 1

        outNii = fullfile(parameters.io.dir_debug_preproc,...
            sprintf('balloon_mask_final%s.nii', parameters.io.output_affix));

        niftiwrite(uint8(SKULL_BALLON), outNii, 'Compressed', true);

        % fprintf("Saved: %s\n", outNii);
    end

    %% [DEBUG] Visualize the expanded skull
    % Note: this seems computationally heavy on the HPC
    % There are like;ly ways to optimize, but it will be inactive for now.
    
    if parameters.headmodel.skull_wrap_visualize == 1
        skull_rubber_wrap_visualize(parameters, SKULL, ZADDED, BALLOON);
    end

end

function BW = rubber_wrap_balloon(parameters, BW1, wrapRadius, sz)
% RUBBER_WRAP_BALLOON  Balloon mask: closing of the skull with a wrapRadius sphere,
% holes filled, largest component (uint8). Unchanged from v0.6.1.

    r_int = ceil(wrapRadius);
    [kx,ky,kz] = ndgrid(-r_int:r_int, -r_int:r_int, -r_int:r_int);
    se = (kx.^2 + ky.^2 + kz.^2) <= wrapRadius^2;

    % "Shrink-wrap" / morphological hull:
    % Bridge concavities that are smaller than wrapRadius (-> rubber won't go in).
    BWwrap = convn(logical(BW1), se, 'same') > 0;           % dilate
    BWwrap = convn(BWwrap, se, 'same') == nnz(se);           % erode  → imclose

    % Ensure that the wrap is a continuous, filled region
    BWwrap = imfill_holes_3d(BWwrap);

    % Optional: remove any stray bits and keep largest component again
    CCw = bwconncomp_3d(BWwrap, 26);
    sizesw = cellfun(@numel, CCw.PixelIdxList);
    [~, iw] = max(sizesw);
    BWwrap2 = false(sz);
    BWwrap2(CCw.PixelIdxList{iw}) = true;

    % Choose balloon mask, ensure logical / uint8
    BW = uint8(BWwrap2); clear BWwrap2;

    % [debug] save balloon wrap mask
    if parameters.simulation.debug == 1

        outNii = fullfile(parameters.io.dir_debug_preproc,...
            sprintf('balloon_mask%s.nii', parameters.io.output_affix));

        niftiwrite(BW, outNii, 'Compressed', true);
    end
end
