function [bg_slice, transducer_bowl, overlay_image, ax1, ax2, bg_min, bg_max, h] = ...
    plot_overlay(overlay_image, bg_image, transducer_bowl, parameters, slice, trans_pos, focus_pos, max_data_pos, options)
% PLOT_OVERLAY  Overlay a metric map on a 2D slice of a 3D background image
%
% Extracts a specified orthogonal slice from a 3D volume and overlays a
% metric (e.g., acoustic intensity) with alpha-scaled colouring. Marks
% transducer, focus, and maximum intensity positions.
%
% Use as:
%   [bg_slice, transducer_bowl, overlay_image, ax1, ax2, bg_min, bg_max, h] = ...
%       plot_overlay(overlay_image, bg_image, transducer_bowl, parameters, ...
%           slice, trans_pos, focus_pos, max_data_pos)
%   [bg_slice, transducer_bowl, overlay_image, ax1, ax2, bg_min, bg_max, h] = ...
%       plot_overlay(..., options)
%
% Input:
%   overlay_image   - [Nx x Ny x Nz] metric volume to overlay
%   bg_image        - [Nx x Ny x Nz] anatomical background volume
%   transducer_bowl - [Nx x Ny x Nz] binary transducer bowl mask
%   parameters      - (1,1) simulation parameters struct
%   slice           - {axis, index} cell specifying the slice ('x', 'y', or 'z')
%   trans_pos       - [1x3] transducer position in grid coordinates
%   focus_pos       - [1x3] focus position in grid coordinates
%   max_data_pos    - [1x3] maximum intensity position in grid coordinates
%   options         - name-value visualisation settings (show_rectangles,
%                     grid_step, rect_size, overlay thresholds, color_scale, etc.)
%
% Output:
%   bg_slice        - extracted 2D background slice
%   transducer_bowl - extracted 2D transducer bowl slice
%   overlay_image   - extracted 2D overlay slice
%   ax1             - handle to background axes
%   ax2             - handle to overlay axes
%   bg_min          - minimum background intensity
%   bg_max          - maximum background intensity
%   h               - figure handle
%
% See also: PLOT_OVERLAY_2D

    arguments
        overlay_image (:,:,:)
        bg_image (:,:,:)
        transducer_bowl (:,:,:)
        parameters 
        slice cell
        trans_pos (:,3)
        focus_pos (:,3)
        max_data_pos (1,3)
        options.show_rectangles = 1
        options.grid_step = parameters.grid.resolution_mm
        options.rect_size = 2
        options.overlay_threshold_low (1,1) = min(overlay_image(:))
        options.overlay_threshold_high (1,1) = min(overlay_image(:)) + ...
            (max(overlay_image(:)) - min(overlay_image(:))) * 0.8
        options.overlay_color_range = []
        options.use_overlay_alpha (1,1) = 1
        options.color_scale = 'viridis'
        options.rotation = 0
        options.show_colorbar = 1
        options.ticks = []
        options.tick_labels = []
        options.segmented_img = []
        options.bg_range = []
        options.overlay_segmented = 0
        options.do_transpose (1,1) logical = false
        options.flip_rows    (1,1) logical = false
        options.flip_cols    (1,1) logical = false
    end

    %% Validate input positions against image boundaries
    % The transducer may lie outside the image (e.g. beyond a tight T1 field
    % of view); its marker and outline are then drawn past the image edge.
    if any(focus_pos > size(bg_image), 'all') || any(focus_pos < 1, 'all')
        error('Focus point is outside of image boundaries');
    end
    if any(max_data_pos > size(bg_image))
        warn('Max intensity point is outside of image boundaries. Regularizing to max. of dimensions');
        max_data_pos = min([max_data_pos; size(bg_image)]);
    end

    %% Set thresholds and color range for intensity map
    if options.overlay_threshold_low == options.overlay_threshold_high
        options.overlay_threshold_low = options.overlay_threshold_low - 0.05;
    end
    if isempty(options.overlay_color_range)
        clim_lo = max([options.overlay_threshold_low, min(overlay_image(:)), 0]);
        clim_hi = max(overlay_image(:));
        if isnan(clim_lo) || isnan(clim_hi)
            clim_lo = 0; clim_hi = 1;  % all-NaN map — use unit range
        elseif clim_hi <= clim_lo
            clim_hi = clim_lo + 1;  % degenerate range (e.g. all-zero map) — use unit range
        end
        options.overlay_color_range = [clim_lo, clim_hi];
    end


    %% Extract specified slice from images and masks
    % Determine slicing axis and adjust positions accordingly
    slice_x = 1:size(overlay_image,1);
    slice_y = 1:size(overlay_image,2);
    slice_z = 1:size(overlay_image,3);

    % Save full 3D positions before slicing (needed for per-transducer
    % natural_focus computation via actual beam direction).
    trans_pos_3d = trans_pos;
    focus_pos_3d = focus_pos;

    if slice{1} == 'x'
        slice_x = slice{2};
        col_idx = [2, 3];
        if ~isempty(focus_pos)
            focus_pos = focus_pos(:, 2:3);
        end
        if ~isempty(trans_pos)
            trans_pos = trans_pos(:, 2:3);
        end
        max_data_pos = max_data_pos(2:3);
    elseif slice{1} == 'y'
        slice_y = slice{2};
        col_idx = [1, 3];
        if ~isempty(focus_pos)
            focus_pos = focus_pos(:, [1,3]);
        end
        if ~isempty(trans_pos)
            trans_pos = trans_pos(:, [1,3]);
        end
        max_data_pos = max_data_pos([1,3]);
    elseif slice{1} == 'z'
        slice_z = slice{2};
        col_idx = [1, 2];
        if ~isempty(focus_pos)
            focus_pos = focus_pos(:, 1:2);
        end
        if ~isempty(trans_pos)
            trans_pos = trans_pos(:, 1:2);
        end
        max_data_pos = max_data_pos([1,2]);
    else
        error("slice must be a cell array with the first element of 'x','y', or 'z' and a second element a slice number")
    end

    % Compute natural_focus per transducer using the 3D beam direction so
    % orientation follows the actual axis alignment of each transducer.
    if ~isempty(trans_pos)
        nT_ov = size(trans_pos, 1);
        natural_focus = zeros(nT_ov, 2);
        for ti_nf = 1:nT_ov
            tr_i = parameters.transducer(min(ti_nf, numel(parameters.transducer)));
            curv_vox = tr_i.(tr_i.type).curv_radius_mm / parameters.grid.resolution_mm;
            tp3 = trans_pos_3d(ti_nf, :);
            fp3 = focus_pos_3d(min(ti_nf, size(focus_pos_3d, 1)), :);
            beam3 = fp3 - tp3;
            blen = norm(beam3);
            if blen > 0
                nf3 = tp3 + curv_vox * beam3 / blen;
                natural_focus(ti_nf, :) = nf3(col_idx);
            else
                natural_focus(ti_nf, :) = trans_pos(ti_nf, :);
            end
        end
    end
    
    bg_slice = squeeze(bg_image(slice_x, slice_y, slice_z));
    if ~isempty(options.segmented_img)
        segmented_slice = squeeze(options.segmented_img(slice_x, slice_y, slice_z));
    end
    
    if (~isempty(options.segmented_img) && all(options.segmented_img == bg_image,'all')) || (isinteger(bg_image) && max(bg_image(:))< 12)
        bg_slice = mat2gray(bg_slice);
        bg_min =  min(bg_slice(:));
        bg_max =  max(bg_slice(:));

    else
        if ~isempty(options.bg_range)
            bg_min = options.bg_range(1);
            bg_max = options.bg_range(2);
        elseif ~isempty(options.segmented_img)
            bg_slice_brain = bg_slice(segmented_slice>0&segmented_slice<3);
            bg_min =  min(bg_slice_brain(:));
            bg_max =  max(bg_slice_brain(:));
        else
            bg_min = min(bg_slice(:));
            bg_max = max(bg_slice(:));
        end

        bg_slice = mat2gray(bg_slice, double([bg_min, bg_max]));
    end
    if ~isempty(trans_pos)
        if isempty(transducer_bowl)
            transducer_bowl = zeros(size(bg_slice));   % no bowl mask to draw
        elseif ~isequal(size(transducer_bowl), size(overlay_image))
            warning('plot_overlay:transducerBowlSizeMismatch', ...
                'transducer_bowl size %s does not match overlay_image size %s — skipping bowl overlay.', ...
                mat2str(size(transducer_bowl)), mat2str(size(overlay_image)));
            transducer_bowl = zeros(size(bg_slice));
        else
            transducer_bowl = mat2gray(squeeze(transducer_bowl(slice_x, slice_y, slice_z)));
        end
    end
    overlay_image = gather(squeeze(overlay_image(slice_x, slice_y, slice_z)));

    %% Apply NIfTI-derived orientation (transpose + flips) so superior is at top
    if options.do_transpose || options.flip_rows || options.flip_cols
        nr = size(bg_slice, 1);
        nc = size(bg_slice, 2);

        if options.do_transpose
            bg_slice     = bg_slice';
            overlay_image = overlay_image';
            if ~isempty(trans_pos), transducer_bowl = transducer_bowl'; end
            if options.overlay_segmented, segmented_slice = segmented_slice'; end
            % swap the two position components (works for both 1×2 and N×2)
            focus_pos    = focus_pos(:, [2 1]);
            max_data_pos = max_data_pos([2 1]);
            if ~isempty(trans_pos)
                trans_pos     = trans_pos(:, [2 1]);
                natural_focus = natural_focus(:, [2 1]);
            end
            [nr, nc] = deal(nc, nr);
        end

        if options.flip_rows
            bg_slice      = flipud(bg_slice);
            overlay_image  = flipud(overlay_image);
            if ~isempty(trans_pos), transducer_bowl = flipud(transducer_bowl); end
            if options.overlay_segmented, segmented_slice = flipud(segmented_slice); end
            focus_pos(:,1)    = nr + 1 - focus_pos(:,1);
            max_data_pos(1) = nr + 1 - max_data_pos(1);
            if ~isempty(trans_pos)
                trans_pos(:,1)     = nr + 1 - trans_pos(:,1);
                natural_focus(:,1) = nr + 1 - natural_focus(:,1);
            end
        end

        if options.flip_cols
            bg_slice      = fliplr(bg_slice);
            overlay_image  = fliplr(overlay_image);
            if ~isempty(trans_pos), transducer_bowl = fliplr(transducer_bowl); end
            if options.overlay_segmented, segmented_slice = fliplr(segmented_slice); end
            focus_pos(:,2)    = nc + 1 - focus_pos(:,2);
            max_data_pos(2) = nc + 1 - max_data_pos(2);
            if ~isempty(trans_pos)
                trans_pos(:,2)     = nc + 1 - trans_pos(:,2);
                natural_focus(:,2) = nc + 1 - natural_focus(:,2);
            end
        end
    end

    if options.rotation
        R = [cosd(options.rotation) -sind(options.rotation); sind(options.rotation) cosd(options.rotation)];
        if ~isempty(focus_pos)
            focus_pos = round((R * double(focus_pos'))');
        end
        if ~isempty(trans_pos)
            trans_pos     = round((R * double(trans_pos'))');
            natural_focus = round((R * double(natural_focus'))');
        end
        max_data_pos = round(R*double(max_data_pos'));
        overlay_image = imrotate(overlay_image, options.rotation);
        bg_slice = imrotate(bg_slice, options.rotation);
        if options.overlay_segmented
            segmented_slice = imrotate(segmented_slice, options.rotation);
        end
        if ~isempty(trans_pos)
            transducer_bowl = imrotate(transducer_bowl, options.rotation);
        end
        
    end
        
    h = figure;
    ax1 = axes; % the background layer
    bg_img = cat(3, bg_slice, bg_slice, bg_slice);
    overlay_color = [0,0.2,0.7];
    bg_ones = ones(size(bg_img));
    overlay_weight = 0.2;
    overlay_img  = reshape(overlay_color, 1, 1,3).*bg_ones;
    image(bg_img+overlay_weight*overlay_img);
    axis image;
    axis off;
    
    % draw all transducers (if grid was properly set up)
    if ~isempty(trans_pos) && parameters.modules.run_grid_setup == 1
        options.grid_step = parameters.grid.resolution_mm;
        nT_draw = size(trans_pos, 1);
        for ti_draw = 1:nT_draw
            fp_draw = focus_pos(min(ti_draw, size(focus_pos,1)), :);
            nf_draw = natural_focus(ti_draw, :);
            % Skip the overlay when the beam is nearly perpendicular to the
            % slice plane: the 2D projected trans→focus vector would be
            % degenerate, producing a garbage orientation (e.g. a lateral
            % transducer on a sagittal/z-slice).
            beam2d = fp_draw - trans_pos(ti_draw,:);
            fp3_ti = focus_pos_3d(min(ti_draw, size(focus_pos_3d,1)), :);
            beam3d = fp3_ti - trans_pos_3d(ti_draw,:);
            in_plane_frac = norm(beam2d) / max(norm(beam3d), eps);
            if in_plane_frac < 0.2
                continue;
            end
            plot_transducer_overlay(parameters, trans_pos(ti_draw,:), fp_draw, nf_draw, ...
                max_data_pos, options, 0.3, [0.2 0.6 1], ti_draw);
        end
    end
    
    if options.overlay_segmented
        ax3 = axes;
        imagesc(ax3, segmented_slice,'alphadata', 0.3);
        axis image;
        axis off;
    end
    
    ax2 = axes;
        
    if options.use_overlay_alpha
        intensity_alpha = rescale(overlay_image, 'InputMin', options.overlay_threshold_low, 'InputMax', options.overlay_threshold_high);
    else
        intensity_alpha = ones(size(overlay_image));
        intensity_alpha(overlay_image==min(overlay_image(:))) = 0;
    end
    
    imagesc(ax2, overlay_image,'alphadata', intensity_alpha);

    cr = options.overlay_color_range;
    if any(~isfinite(cr))
        cr = [0, 1];
    elseif cr(2) <= cr(1)
        cr(2) = cr(1) + 1;
    end
    if exist("clim")==2 % renamed in R2022a
        clim(cr);
    elseif exist("caxis")==2
        caxis(cr);
    end
    % use requested color scale (or revert to MATLAB default)
    try
        colormap(ax2, options.color_scale);
    catch
        colormap(ax2, 'parula');  % Built-in MATLAB default
        warn('Using parula instead of %s', options.color_scale);
    end

    ax2.Visible = 'off';
    axis image
    axis off;
    
    if options.show_rectangles
        rect_size = options.rect_size;
        for ti_rect = 1:size(focus_pos, 1)
            rectangle('Position', [focus_pos(ti_rect,2)-rect_size/2 focus_pos(ti_rect,1)-rect_size/2 rect_size*2+1 rect_size*2+1], 'EdgeColor', 'r', 'LineWidth',1,'LineStyle','-')
        end
        rectangle('Position', [max_data_pos(2)-rect_size/2 max_data_pos(1)-rect_size/2 rect_size*2+1 rect_size*2+1], 'EdgeColor', 'b', 'LineWidth',1,'LineStyle','-')
        text(max_data_pos(2), max_data_pos(1)+10, sprintf('%.1f mm', max_data_pos(2)*parameters.grid.resolution_mm), 'Color', 'w')
    end

    linkaxes([ax1, ax2], 'xy'); % Synchronize both axes to avoid shifts
    
    ax2.TightInset;
    ax1.TightInset;
    if options.show_colorbar
       C = colorbar(ax2);
       C.Position(4) = ax1.Position(4)*0.935;
       C.Position(2) = ax1.Position(2)+0.025;
       C.Position(1) = ax1.Position(1)+ax1.Position(3)-0.03;
       C.Color = 'white';
       if ~isempty(options.ticks)
           C.Ticks = options.ticks;
       end
       if ~isempty(options.tick_labels)
           C.TickLabels = options.tick_labels;
       end
           
    end
    ax2.Position = ax1.Position;
    
    child = ax1.Children(end);

    if isa(child, 'matlab.graphics.primitive.Image')
        ax2_colour = child.CData(1,1,:);
    elseif isa(child, 'matlab.graphics.chart.primitive.Line')
        ax2_colour = child.Color;
    else
        error('Unknown child type');
    end
    
    if any(ax2_colour > 1)
        ax2_colour = zeros(size(ax2_colour));
    end
    set(gcf,'color',ax2_colour);
end
