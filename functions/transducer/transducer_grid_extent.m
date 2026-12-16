function [lo, hi] = transducer_grid_extent(tr, trans_pos, focus_pos, grid_res_mm, parameters)
% TRANSDUCER_GRID_EXTENT  Voxel bounding box of a whole transducer, also where it leaves the volume
%
% Rasterises the transducer with TRANSDUCER_SETUP on a box around its
% position (trans_pos) that holds all of it, and returns the box of its voxels
% in the coordinates of trans_pos. Unlike a mask on the simulation volume,
% the result covers the parts outside that volume (negative indices or
% beyond its size), so callers can pad the volume until the whole source
% fits: kWaveArray drops source points outside the grid without a warning.
%
% Use as:
%   [lo, hi] = transducer_grid_extent(tr, trans_pos, focus_pos, grid_res_mm, parameters)
%
% Input:
%   tr          - (1,1) transducer struct (as for TRANSDUCER_SETUP)
%   trans_pos   - [1x2/3] transducer position [voxels]
%   focus_pos   - [1x2/3] focus position [voxels]
%   grid_res_mm - grid spacing [mm]
%   parameters  - PRESTUS config (matrix transducers)
%
% Output:
%   lo, hi - [1x2/3] first and last voxel of the transducer per axis, in the
%            frame of trans_pos (lo may be < 1 and hi beyond the volume)
%
% See also: TRANSDUCER_SETUP, PREPROC_CROP_GRID

arguments
    tr          (1,1) struct
    trans_pos   (1,:) double
    focus_pos   (1,:) double
    grid_res_mm (1,1) double {mustBePositive}
    parameters  (1,1) struct
end

    half = ceil(extent_guess_mm(tr) / grid_res_mm) + 2;     % box half-width [voxels]
    nd = numel(trans_pos);
    for attempt = 1:4
        off = round(trans_pos) - half - 1;                   % box voxel 1 = volume voxel off + 1
        dims = repmat(2 * half + 1, 1, nd);
        mask = transducer_setup(tr, trans_pos - off, focus_pos - off, dims, grid_res_mm, parameters);
        mask = mask ~= 0;
        if ~any(mask(:))
            error('PRESTUS:transducerExtent:empty', 'The transducer has no voxels at %.2f mm resolution.', grid_res_mm);
        end
        idx = cell(1, nd);
        [idx{:}] = ind2sub(size(mask), find(mask));
        P = [idx{:}];
        lo_box = min(P, [], 1);
        hi_box = max(P, [], 1);
        if all(lo_box > 1) && all(hi_box < dims)               % not cut by the box: complete
            lo = lo_box + off;
            hi = hi_box + off;
            return
        end
        half = ceil(1.5 * half);
    end
    error('PRESTUS:transducerExtent:tooLarge', ...
        'The transducer still touches its %d-voxel box after enlarging it; check its geometry.', 2 * half + 1);
end

function e = extent_guess_mm(tr)
% Distance from trans_pos that holds the transducer: aperture radius and bowl
% depth (both at most the aperture radius for a bowl up to a hemisphere)
    a = 30;
    switch char(tr.type)
        case 'annular'
            a = max(tr.annular.elem_od_mm) / 2;
        case 'matrix'
            if isfield(tr.matrix, 'outer_diameter_mm') && ~isempty(tr.matrix.outer_diameter_mm)
                a = tr.matrix.outer_diameter_mm / 2;
            end
    end
    e = sqrt(2) * a + 5;
end
