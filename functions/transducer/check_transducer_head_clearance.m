function [gaps, shifts] = check_transducer_head_clearance(parameters, medium_masks, planimg, opts)
% CHECK_TRANSDUCER_HEAD_CLEARANCE  Find transducers that lie inside the head
%
% For each transducer, measures the gap between its exit plane and the head
% within the aperture on the simulation grid (TP_HEAD_CLEARANCE) and acts
% when head tissue lies more than placement.max_head_overlap_mm behind the
% exit plane, that is inside the bowl or the housing. This holds for every
% placement mode; heuristic, mni, plantus and tus_entry placement keep
% placement.skin_gap_mm by construction, while manual and neuronavigation
% poses can end up inside the head (e.g. a pose outside the head converted
% through the nonlinear MNI warp, or a tracked pose registered a few mm
% into the scalp).
%
% placement.head_overlap_action sets what happens then:
%   'shift' (default) - warn and return the outward shift that puts the exit
%                       plane on the scalp (shifts(i) = overlap); PRESTUS_PIPELINE
%                       moves the transducer and its focus back along the beam
%                       axis by that amount (SHIFT_TRANSDUCERS_OUTWARD) and repeats
%                       the grid stage. Annular transducers only; an overlap above
%                       placement.max_head_shift_mm, or a matrix array, still errors.
%   'error'           - stop the run; the error names the outward shift and,
%                       for annular transducers, the corrected apex in T1 voxels.
%
% The outer ear is left out of the measure when placement.ears.ignore_in_clearance
% is set (default): the pinna is soft and folds under a transducer. Only when
% the check would fail, EAR_POINTS_GRID places a point at each ear from the
% SimNIBS fiducials and EAR_MASK marks the pinna around it; the gap is then
% measured with the pinna counted as water. Without the fiducials the check
% runs on the full head and says so.
%
% Runs for layered 3D media only; water runs and axisymmetric grids are skipped.
%
% Use as:
%   [gaps, shifts] = check_transducer_head_clearance(parameters, medium_masks, planimg)
%   [gaps, shifts] = check_transducer_head_clearance(..., Action='error')
%
% Input:
%   parameters   - PRESTUS config struct after the grid stage (transducer
%                  positions in simulation-grid voxels)
%   medium_masks - label map on the simulation grid
%   planimg      - planning image struct (t1_header for the corrected apex; optional)
%   Action       - 'shift' or 'error'; overrides placement.head_overlap_action
%                  (PRESTUS_PIPELINE passes 'error' after a shift)
%
% Output:
%   gaps   - [n_transducers x 1] exit plane to head [mm] (negative: overlap;
%            NaN: no head within 30 mm, or check skipped)
%   shifts - [n_transducers x 1] outward shift to apply [mm]; 0 where none
%
% See also: TP_HEAD_CLEARANCE, SHIFT_TRANSDUCERS_OUTWARD, EAR_MASK, EAR_POINTS_GRID,
%   EAR_OPTIONS, PRESTUS_PIPELINE

arguments
    parameters   (1,1) struct
    medium_masks
    planimg      (1,1) struct = struct()
    opts.Action  {mustBeTextScalar} = ''
end

    n = numel(parameters.transducer);
    gaps = NaN(n, 1);
    shifts = zeros(n, 1);
    action = char(opts.Action);
    if isempty(action)
        action = 'shift';
        if isfield(parameters, 'placement') && isfield(parameters.placement, 'head_overlap_action') && ...
                ~isempty(parameters.placement.head_overlap_action)
            action = char(parameters.placement.head_overlap_action);
        end
    end
    if ~any(strcmp(action, {'shift', 'error'}))
        error('PRESTUS:placement:badOverlapAction', ...
            'placement.head_overlap_action must be ''shift'' or ''error'', not ''%s''.', action);
    end
    max_shift = 15;
    if isfield(parameters, 'placement') && isfield(parameters.placement, 'max_head_shift_mm') && ...
            ~isempty(parameters.placement.max_head_shift_mm)
        max_shift = double(parameters.placement.max_head_shift_mm);
    end
    if ~strcmp(parameters.simulation.medium, 'layered') || isempty(medium_masks) || ...
            ~isnumeric(medium_masks) || ndims(medium_masks) ~= 3
        return
    end
    if isfield(parameters.grid, 'axisymmetric') && isequal(parameters.grid.axisymmetric, 1)
        return
    end

    tol = 1;
    if isfield(parameters.placement, 'max_head_overlap_mm') && ~isempty(parameters.placement.max_head_overlap_mm)
        tol = double(parameters.placement.max_head_overlap_mm);
    end
    skin_gap = 5;
    if isfield(parameters.placement, 'skin_gap_mm') && ~isempty(parameters.placement.skin_gap_mm)
        skin_gap = double(parameters.placement.skin_gap_mm);
    end
    water = find(strcmp(fieldnames(parameters.medium_properties), 'water'));
    if isempty(water), water = 0; end
    res = parameters.grid.resolution_mm;
    ear = ear_options(parameters.placement);
    no_ear = [];            % label map without the outer ear, made when first needed

    for ti = 1:n
        tr = parameters.transducer(ti);
        tp = double(tr.trans_pos(:)');
        if strcmp(tr.type, 'annular')
            ax = double(tr.focus_pos(:)') - tp;
        else
            ax = [0 0 1];          % matrix arrays emit along +z (CREATE_MATRIX_KARRAY)
        end
        if numel(tp) ~= 3 || norm(ax) == 0
            continue
        end
        c = tp_head_clearance(medium_masks, water, tp, ax, tr.(tr.type), res);
        gaps(ti) = c.gap_mm;
        if isnan(c.gap_mm)
            fprintf('[placement] Transducer %d: no head within 30 mm of the exit plane (aperture radius %.1f mm).\n', ...
                ti, c.radius_mm);
            continue
        end
        fprintf('[placement] Transducer %d: exit plane %.1f mm from the head within the aperture (radius %.1f mm).\n', ...
            ti, c.gap_mm, c.radius_mm);
        if -c.gap_mm <= tol
            continue
        end
        ear_text = '';
        if ear.ignore_in_clearance
            if isempty(no_ear)
                no_ear = without_ears(medium_masks, parameters, planimg, water, res, ear);
            end
            if isnumeric(no_ear)
                c = tp_head_clearance(no_ear, water, tp, ax, tr.(tr.type), res);
                gaps(ti) = c.gap_mm;
                fprintf('[placement] Transducer %d: exit plane %.1f mm from the head without the outer ear.\n', ...
                    ti, c.gap_mm);
                if isnan(c.gap_mm) || -c.gap_mm <= tol
                    continue
                end
                ear_text = ' (outer ear already left out)';
            end
        end

        overlap = -c.gap_mm;
        at_least = '';
        if c.saturated, at_least = 'at least '; end
        % Move back: exit plane on the scalp (gap 0, inside the tolerance with a
        % margin for voxelisation). A saturated measure has no known overlap.
        if strcmp(action, 'shift') && strcmp(tr.type, 'annular') && ~c.saturated && overlap <= max_shift
            shifts(ti) = overlap;
            warning('PRESTUS:placement:transducerShifted', ...
                ['Transducer %d lies inside the head: head tissue reaches %.1f mm behind its exit plane ' ...
                 '(tolerance placement.max_head_overlap_mm = %g mm)%s. MOVING IT %.1f mm OUTWARD along the ' ...
                 'beam axis so that the exit plane sits on the scalp; the focus moves %.1f mm with it ' ...
                 '(focal_distance_ep unchanged). The simulated pose differs from the input pose; ' ...
                 'state.head_clearance_shift_mm records the shift. Set placement.head_overlap_action: ''error'' to stop instead.'], ...
                ti, overlap, tol, ear_text, overlap, overlap);
            continue
        end
        shift_note = '';
        if strcmp(action, 'shift')
            if ~strcmp(tr.type, 'annular')
                shift_note = ' No automatic shift for matrix arrays.';
            elseif c.saturated
                shift_note = ' No automatic shift: the overlap is deeper than the measured range.';
            else
                shift_note = sprintf(' No automatic shift above placement.max_head_shift_mm = %g mm.', max_shift);
            end
        end
        shift = overlap + skin_gap;
        fix = '';
        if strcmp(tr.type, 'annular') && isfield(parameters, 'state') && ...
                isfield(parameters.state, 'planned_trans_t1_vox') && size(parameters.state.planned_trans_t1_vox, 1) >= ti && ...
                isfield(parameters.state, 'planned_focus_t1_vox') && size(parameters.state.planned_focus_t1_vox, 1) >= ti && ...
                isfield(planimg, 't1_header') && ~isempty(planimg.t1_header)
            t1_tp = parameters.state.planned_trans_t1_vox(ti, :);
            t1_fp = parameters.state.planned_focus_t1_vox(ti, :);
            t1_res = double(planimg.t1_header.PixelDimensions(1));
            u = (t1_fp - t1_tp) / norm(t1_fp - t1_tp);
            fix = sprintf([' Moving the apex %.1f mm outward along the axis gives T1 voxel [%s] (1-based) with ' ...
                'placement.skin_gap_mm = %g; raise focal_distance_ep by %.1f mm to keep the focus.'], ...
                shift, strjoin(compose('%.1f', t1_tp - u * shift / t1_res), ' '), skin_gap, shift);
        end
        error('PRESTUS:placement:transducerInHead', ...
            ['Transducer %d lies inside the head: head tissue reaches %s%.1f mm behind its exit plane ' ...
             '(inside the bowl or housing; tolerance placement.max_head_overlap_mm = %g mm)%s.%s%s ' ...
             'Check trans_pos and its coordinate space, or use a placement mode that keeps a skin gap (mni, heuristic).'], ...
            ti, at_least, overlap, tol, ear_text, shift_note, fix);
    end
end


function out = without_ears(medium_masks, parameters, planimg, water, res, ear)
% Label map with the outer ear set to water; a note (char) when no ear point is known
    [pts, note] = ear_points_grid(parameters, planimg, ear.posterior_shift_mm);
    if isempty(pts)
        out = note;
        fprintf('[placement] Outer ear not left out: %s.\n', note);
        return
    end
    names = fieldnames(parameters.medium_properties);
    labels = struct('water', water, 'skin', find(strcmp(names, 'skin')), 'brain', find(strcmp(names, 'brain')));
    if isempty(labels.skin)
        out = 'no skin label';
        fprintf('[placement] Outer ear not left out: %s.\n', out);
        return
    end
    [m, info] = ear_mask(medium_masks, labels, pts, res, ...
        'SearchRadiusMm', ear.search_radius_mm, 'OpeningRadiusMm', ear.opening_radius_mm);
    for k = 1:numel(info)
        fprintf('[placement] Ear point %d at grid [%s]: outer ear %.1f ml.\n', k, ...
            strjoin(compose('%.1f', info(k).point), ' '), info(k).volume_ml);
    end
    out = medium_masks;
    out(m) = water;          % label 0 (no water layer) also counts as water
end
