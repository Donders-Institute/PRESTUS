function [medium_masks] = preproc_crop_eCSF(parameters, medium_masks, segmented_img, trans_pos_grid)
% PREPROC_CROP_ECSF  Expand CSF mask to exclude distant bone from the simulation grid
%
% Dilates the CSF tissue label and sets all voxels outside the expanded
% CSF region to water, effectively removing distant bone from the medium
% masks before grid cropping.
%
% Use as:
%   medium_masks = preproc_crop_eCSF(parameters, medium_masks, segmented_img, trans_pos_grid)
%
% Input:
%   parameters     - (1,1) simulation configuration struct
%   medium_masks   - [Nx x Ny x Nz] medium label array
%   segmented_img  - [Nx x Ny x Nz] SimNIBS tissue label volume
%   trans_pos_grid - [1x3] transducer position in voxel coordinates
%
% Output:
%   medium_masks - updated medium label array with distant bone set to water
%
% See also: PREPROC_CROP_GRID, HEAD_SMOOTH_AND_CROP

    seg_labels = charm_seg_labels();
    if isfield(seg_labels, 'csf')
        % get CSF mask
        csf_mask = segmented_img==getidx(seg_labels,'csf');
        expansion_voxels = ceil(parameters.headmodel.csf_expansion / parameters.grid.resolution_mm);
        csf_mask_expanded = dilate_box_same(csf_mask, expansion_voxels);
        % Mask out non-CSF-expanded regions (i.e., set to water layer)
        medium_masks(~csf_mask_expanded) = find(strcmp(fieldnames(parameters.medium_properties), 'water'));
        % [DEBUG] Visualize CSF expansion at transducer y-slice
        if parameters.simulation.debug == 1
            h = figure;
            imshowpair(squeeze(medium_masks(:, trans_pos_grid(2), :)), ...
                squeeze(csf_mask_expanded(:, trans_pos_grid(2), :)), 'falsecolor');
            title('CSF mask (pink) and the segmented image (white)');
            output_plot_filename = fullfile(parameters.io.dir_debug_preproc, ...
                sprintf('sub-%03d_%s_skull_csf_mask%s.png', ...
                parameters.subject_id, parameters.simulation.medium, parameters.io.output_affix));
            saveas(h, output_plot_filename, 'png');
            close(h);
        end
    else
        warn("CSF layer not specified or unknown ... will not use expanded CSF mask...");
    end
end

function M = dilate_box_same(M, k)
% DILATE_BOX_SAME  convn(M, ones(k,k,k), 'same') > 0, as one moving maximum per axis
%
% A solid box is separable, so its dilation is a maximum along each axis in turn.
% The window matches convn's 'same' alignment: k-1-floor(k/2) voxels before and
% floor(k/2) after (39 and 40 for k = 80), with zeros outside the array. The cost
% grows with k instead of k^3 (k = 80, the default 40 mm at 0.5 mm: about 100 s before, under 1 s now).
    if k < 1
        M = convn(logical(M), ones(k, k, k, 'logical'), 'same') > 0;   % as before
        return
    end
    M = uint8(M);
    for d = 1:3
        M = movmax(M, [k - 1 - floor(k/2), floor(k/2)], d);
    end
    M = M > 0;
end
