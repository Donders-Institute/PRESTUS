function [ep_mm, info] = resolve_target_focal_distance(tr, origin_mm, axis_dir, target_mm, mode_label, options)
% RESOLVE_TARGET_FOCAL_DISTANCE  Focal depth setting for a placement that knows its target
%
% Placement modes that choose the transducer pose from a target (PlanTUS,
% TUS_entry) project the focus along the beam axis by the focal depth
% setting. This function returns that setting:
%   - focal_distance_ep (or focal_distance_bowl) empty: the exit-plane-to-target
%     distance along the beam axis, so the device is set to focus on the target;
%   - set: the configured value, with a warning when it puts the focus more
%     than TOLERANCE_MM from the target along the axis (the focus then lies
%     short of or beyond the target, as a copied value from another target
%     would do).
%
% Use as:
%   [ep_mm, info] = resolve_target_focal_distance(tr, origin_mm, axis_dir, target_mm, mode_label)
%   ... = resolve_target_focal_distance(..., 'Origin', 'apex')
%
% Input:
%   tr         - one transducer struct (type and geometry resolved)
%   origin_mm  - [1x3] exit-plane centre [mm] (or the bowl apex, with
%                'Origin', 'apex')
%   axis_dir   - [1x3] beam direction, from the transducer into the head
%   target_mm  - [1x3] target position [mm], same frame as origin_mm
%   mode_label - placement mode for messages, e.g. 'PlanTUS'
%   options    - 'Origin': 'exit_plane' (default) | 'apex' (origin_mm is the
%                bowl apex; the exit plane lies the apex-to-exit-plane depth
%                further along the axis)
%
% Output:
%   ep_mm - focal depth setting from the exit plane [mm]
%   info  - struct: target_ep_mm (exit plane to target along the axis),
%           lateral_mm (target distance from the axis), derived (true when
%           ep_mm was derived from the target)
%
% See also: FOCAL_DISTANCE_CALCULATION, POSITION_TRANSDUCER_PLANTUS,
%           POSITION_TRANSDUCER_TUS_ENTRY

arguments
    tr (1,1) struct
    origin_mm (1,3) double {mustBeFinite}
    axis_dir (1,3) double {mustBeFinite}
    target_mm (1,3) double {mustBeFinite}
    mode_label (1,:) char
    options.Origin (1,:) char {mustBeMember(options.Origin, {'exit_plane', 'apex'})} = 'exit_plane'
end

    % Above voxel rounding of the positions (about 1 mm) and well below the
    % focal length of TUS transducers (tens of mm), so a warning means the
    % setting was chosen for another depth
    TOLERANCE_MM = 5;

    if norm(axis_dir) == 0
        error('PRESTUS:placement:noBeamAxis', '%s: the beam axis has zero length.', mode_label);
    end
    u = axis_dir / norm(axis_dir);
    exit_mm = origin_mm;
    if strcmp(options.Origin, 'apex')
        exit_mm = origin_mm + bowl_depth(tr) * u;
    end
    d = target_mm - exit_mm;
    info.target_ep_mm = dot(d, u);
    info.lateral_mm = norm(d - info.target_ep_mm * u);

    configured = configured_ep(tr);
    info.derived = isempty(configured);
    if info.derived
        if info.target_ep_mm <= 0
            error('PRESTUS:placement:targetBehindExitPlane', ...
                ['%s: the target lies %.1f mm behind the exit plane along the beam axis, so no ' ...
                 'focal depth setting reaches it. Check the target and the placement.'], ...
                mode_label, -info.target_ep_mm);
        end
        ep_mm = info.target_ep_mm;
        fprintf(['[%s] focal_distance_ep derived from the target: %.1f mm (exit plane to target ' ...
                 'along the beam axis; target %.1f mm off the axis).\n'], ...
                mode_label, ep_mm, info.lateral_mm);
    else
        ep_mm = configured;
        miss = ep_mm - info.target_ep_mm;
        if abs(miss) > TOLERANCE_MM
            side = 'beyond';
            if miss < 0; side = 'short of'; end
            warning('PRESTUS:placement:focusOffTarget', ...
                ['%s: focal_distance_ep %.1f mm puts the planned focus %.1f mm %s the target ' ...
                 '(exit plane to target: %.1f mm along the beam axis). Set focal_distance_ep: %.1f, ' ...
                 'or [] to derive it from the target.'], ...
                mode_label, ep_mm, abs(miss), side, info.target_ep_mm, info.target_ep_mm);
        end
    end
end

function ep = configured_ep(tr)
% focal_distance_ep, else focal_distance_bowl minus the apex-to-exit-plane
% depth (as FOCAL_DISTANCE_CALCULATION), else [].
    ep = [];
    if isfield(tr, 'focal_distance_ep') && ~isempty(tr.focal_distance_ep)
        ep = double(tr.focal_distance_ep(1));
    elseif isfield(tr, 'focal_distance_bowl') && ~isempty(tr.focal_distance_bowl)
        ep = double(tr.focal_distance_bowl(1)) - bowl_depth(tr);
    end
end

function depth = bowl_depth(tr)
    depth = 0;
    if isfield(tr, 'type') && (ischar(tr.type) || isstring(tr.type)) && ~isempty(tr.type) && ...
            isfield(tr, char(tr.type))
        depth = annular_bowl_depth_mm(tr.(char(tr.type)));
    end
end
