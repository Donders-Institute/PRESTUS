function sources = skull_reconciled_sources()
% SKULL_RECONCILED_SOURCES  The pct.bone_source values whose skull SKULL_RECONCILE builds
%
% These sources define the skull by a bone mask that is not the
% segmentation's skull label; SKULL_RECONCILE cleans it, raises bone HU below
% pct.bone_hu_threshold to it, and relabels segmentation skull outside it. The
% pct.bone_* settings count for these sources only (cache signature, Nexus,
% BabelBrain bridge).
%
% Use as:
%   sources = skull_reconciled_sources()
%
% Output:
%   sources - cell array of pct.bone_source values
%
% See also: SKULL_BONE_SOURCE, SKULL_RECONCILE

    sources = {'hu', 'mask', 'segmentation_bone'};
end
