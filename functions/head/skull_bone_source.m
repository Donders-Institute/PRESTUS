function source = skull_bone_source(parameters)
% SKULL_BONE_SOURCE  Where this run's skull layer comes from
%
% pct.bone_source: 'segmentation' (the skull label of the (pseudo-)CT tissue
% mask: the segmentation's bone dilated by one voxel, holes filled by
% SKULL_FILL_HOLES), 'segmentation_bone' (the segmentation's own bone labels,
% without that dilation, PCT_LOAD_BONE_MASK), 'hu' (an HU threshold on the
% simulation grid, SKULL_FROM_HU), or 'mask' (a bone mask file,
% PCT_LOAD_BONE_MASK). Every source in SKULL_RECONCILED_SOURCES is reconciled
% with the segmentation by SKULL_RECONCILE, which raises bone HU below
% pct.bone_hu_threshold to it. 'hu' and 'segmentation_bone' need a CT
% (pct.enabled); without one the segmentation is used.
%
% Use as:
%   source = skull_bone_source(parameters)
%
% Input:
%   parameters - PRESTUS parameters (pct.bone_source, pct.enabled)
%
% Output:
%   source - 'segmentation', 'segmentation_bone', 'hu' or 'mask'
%
% See also: SKULL_RECONCILED_SOURCES, SKULL_RECONCILE, SKULL_FROM_HU, PCT_LOAD_BONE_MASK

    source = char(get_field(parameters, {'pct', 'bone_source'}, 'segmentation'));
    switch source
        case 'segmentation'
        case {'hu', 'segmentation_bone'}
            if ~isequal(get_field(parameters, {'pct', 'enabled'}, 0), 1)
                source = 'segmentation';
            end
        case 'mask'
        otherwise
            error('skull_bone_source:badSource', ...
                ['pct.bone_source must be ''segmentation'', ''segmentation_bone'', ''hu'' or ''mask'' ' ...
                 '(got ''%s'').'], source);
    end
end
