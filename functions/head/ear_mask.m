function [mask, info] = ear_mask(medium_masks, labels, ear_points, voxel_mm, options)
% EAR_MASK  Outer-ear (pinna) voxels on the simulation grid
%
% Marks the outer ear as the part of the skin that sticks out of the head as
% a thin structure near an ear landmark. For each ear point:
%   1. Search region: voxels within SearchRadiusMm of the ear point.
%   2. Solid head: everything except the outside water, i.e. the water
%      connected to the water voxel farthest from any tissue. Enclosed water
%      (air cells, CSF) thus counts as head; water that lies closer to brain
%      than to skin (CSF, which the layered medium labels as water) counts
%      as head even where it leaks to the outside through gaps in the skull
%      label or the grid edge. Without this, scalp and skull form a shell
%      too thin for step 3.
%   3. Morphological opening of the solid head with a ball of radius
%      OpeningRadiusMm: erosion then dilation keeps every region a ball of
%      that radius fits into (the head), and removes structures thinner
%      than its diameter (the pinna).
%   4. Ear: skin voxels in the search region that the opening removed; of
%      these, the largest 6-connected component.
% The mask is meant for checks that should ignore the deformable outer ear
% (CHECK_TRANSDUCER_HEAD_CLEARANCE); it does not change the medium.
%
% Use as:
%   [mask, info] = ear_mask(medium_masks, labels, ear_points, voxel_mm)
%   [mask, info] = ear_mask(..., 'SearchRadiusMm', 40, 'OpeningRadiusMm', 8)
%
% Input:
%   medium_masks - [Nx x Ny x Nz] label map (simulation grid)
%   labels       - struct with label values: water, skin, and optionally
%                  brain (no brain: no CSF correction); label 0 also counts
%                  as water
%   ear_points   - [n x 3] ear points, grid voxels (1-based), one per ear;
%                  points far outside the grid are skipped
%   voxel_mm     - isotropic voxel size [mm]
%   options.SearchRadiusMm  - search radius around each ear point [mm] (default 40)
%   options.OpeningRadiusMm - radius of the opening ball [mm] (default 8)
%   options.CsfAsHead       - count CSF-like water as head (default true)
%   options.EnclosedAsHead  - count enclosed water as head (default true);
%                             false: only CSF-like water is added
%
% Output:
%   mask - logical [Nx x Ny x Nz], true for outer-ear voxels
%   info - struct array, one per ear point: point (grid voxels), volume_ml,
%          n_voxels, skipped (true when the search region misses the grid)
%
% See also: CHECK_TRANSDUCER_HEAD_CLEARANCE, EAR_POINTS_GRID, TP_HEAD_CLEARANCE

arguments
    medium_masks {mustBeNumeric}
    labels       (1,1) struct
    ear_points   (:,3) double
    voxel_mm     (1,1) double {mustBePositive}
    options.SearchRadiusMm  (1,1) double {mustBePositive} = 40
    options.OpeningRadiusMm (1,1) double {mustBePositive} = 8
    options.CsfAsHead       (1,1) logical = true
    options.EnclosedAsHead  (1,1) logical = true
end

    sz = size(medium_masks);
    if numel(sz) ~= 3
        error('PRESTUS:earMask:not3d', 'ear_mask needs a 3D label map.');
    end
    mask = false(sz);
    info = struct('point', {}, 'volume_ml', {}, 'n_voxels', {}, 'skipped', {});

    r_open = ceil(options.OpeningRadiusMm / voxel_mm);
    [bx, by, bz] = ndgrid(-r_open:r_open);
    se = strel('arbitrary', (bx.^2 + by.^2 + bz.^2) * voxel_mm^2 <= options.OpeningRadiusMm^2);
    half = ceil((options.SearchRadiusMm + options.OpeningRadiusMm) / voxel_mm);
    has_brain = isfield(labels, 'brain') && ~isempty(labels.brain);

    for k = 1:size(ear_points, 1)
        p = ear_points(k, :);
        lo = max(1, floor(p) - half);
        hi = min(sz, ceil(p) + half);
        if any(lo > hi)
            info(end + 1) = struct('point', p, 'volume_ml', 0, 'n_voxels', 0, 'skipped', true); %#ok<AGROW>
            continue
        end
        Ms = medium_masks(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3));
        water = Ms == labels.water | Ms == 0;
        csf = false(size(Ms));
        if options.CsfAsHead && has_brain && any(Ms(:) == labels.brain)
            csf = water & bwdist(Ms == labels.brain) < bwdist(Ms == labels.skin);
        end
        solid = ~water | csf;
        free = water & ~csf;
        if options.EnclosedAsHead && any(free(:))
            [~, seed] = max(reshape(bwdist(~free), [], 1));    % deepest in the outside water
            cc_w = bwconncomp(free, 6);
            k_out = find(cellfun(@(v) any(v == seed), cc_w.PixelIdxList), 1);
            solid = true(size(Ms));
            solid(cc_w.PixelIdxList{k_out}) = false;
        end
        % ball-shaped search region
        [ix, iy, iz] = ndgrid(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3));
        near = ((ix - p(1)).^2 + (iy - p(2)).^2 + (iz - p(3)).^2) * voxel_mm^2 <= options.SearchRadiusMm^2;
        thin = solid & ~imopen(solid, se) & near & Ms == labels.skin;
        cc = bwconncomp(thin, 6);
        n = 0;
        if cc.NumObjects > 0
            [n, best] = max(cellfun(@numel, cc.PixelIdxList));
            [a, b, c] = ind2sub(size(Ms), cc.PixelIdxList{best});
            mask(sub2ind(sz, a + lo(1) - 1, b + lo(2) - 1, c + lo(3) - 1)) = true;
        end
        info(end + 1) = struct('point', p, 'volume_ml', n * voxel_mm^3 / 1000, ...
            'n_voxels', n, 'skipped', false); %#ok<AGROW>
    end
end
