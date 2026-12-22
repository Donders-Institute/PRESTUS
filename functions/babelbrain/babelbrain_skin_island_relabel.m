function [label_map, info] = babelbrain_skin_island_relabel(label_map, mode)
% BABELBRAIN_SKIN_ISLAND_RELABEL  BabelBrain's relabelling of isolated skin islands as brain
%
% BabelBrain's own mask generation (BabelDatasetPreps.py, 0.4.1 and 0.8.8)
% assumes that skin-labelled pieces lying apart from the scalp sit between
% skull and brain, and relabels them as brain: it labels the connected
% components of the skin label (26-connectivity, skimage.measure.label) and
% sets components other than the largest to brain. With BabelBrain's manual
% box FOV (bApplyBOXFOV) only components smaller than 10 % of the largest are
% relabelled, because a cropped domain can split the scalp into near- and
% far-field pieces of similar size. PRESTUS writes BabelBrain's label volume
% itself and so bypasses this step; this function reproduces it.
%
% The relabelled voxels take BabelBrain's brain acoustic and thermal
% properties and count in BabelBrain's brain mask (RatioLosses). PRESTUS's
% own readouts keep their tissue masks.
%
% Use as:
%   [label_map, info] = babelbrain_skin_island_relabel(label_map, mode)
%
% Input:
%   label_map - BabelBrain tissue labels (1 skin, 2/3 bone, 4 brain, 0 water)
%   mode      - 'off' (no change) | 'largest' (all components but the
%               largest; BabelBrain's default, full head FOV) | 'box10'
%               (components < 10 % of the largest; BabelBrain's box FOV and
%               the safer choice on a cropped PRESTUS grid)
%
% Output:
%   label_map - labels with the relabelled skin islands set to 4
%   info      - struct: n_components, n_relabelled (components),
%               vox_relabelled, vox_skin, largest_vox
%
% See also: WRITE_BABELBRAIN_INPUT, BWCONNCOMP_3D

mode = lower(char(mode));
assert(ismember(mode, {'off', 'largest', 'box10'}), ...
    'babelbrain_skin_island_relabel:mode', ...
    'Unknown babelbrain.skin_island_relabel "%s" (off | largest | box10).', mode);
skin = label_map == 1;
info = struct('n_components', 0, 'n_relabelled', 0, 'vox_relabelled', 0, ...
    'vox_skin', nnz(skin), 'largest_vox', 0);
if strcmp(mode, 'off') || ~any(skin(:))
    return
end
CC = bwconncomp_3d(skin, 26);
n_vox = cellfun(@numel, CC.PixelIdxList);
info.n_components = CC.NumObjects;
[info.largest_vox, i_max] = max(n_vox);
relabel = true(1, CC.NumObjects);
relabel(i_max) = false;
if strcmp(mode, 'box10')
    relabel = relabel & n_vox < 0.1 * info.largest_vox;
end
idx = vertcat(CC.PixelIdxList{relabel});
label_map(idx) = 4;
info.n_relabelled   = nnz(relabel);
info.vox_relabelled = numel(idx);
end
