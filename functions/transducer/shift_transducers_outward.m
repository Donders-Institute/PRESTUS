function parameters = shift_transducers_outward(parameters, shifts_mm, t1_header)
% SHIFT_TRANSDUCERS_OUTWARD  Move transducers back along their beam axis
%
% Moves transducer(i).trans_pos and focus_pos of each annular transducer
% shifts_mm(i) mm away from the head along the axis from trans_pos to
% focus_pos. The apex-to-focus distance is kept, so the focus moves with the
% transducer (focal_distance_ep unchanged). Positions are T1 voxels, as after
% the placement stage; the shift is applied in mm with the T1 voxel size.
% The applied shifts are recorded in state.head_clearance_shift_mm.
%
% PRESTUS_PIPELINE calls this when CHECK_TRANSDUCER_HEAD_CLEARANCE finds a
% transducer inside the head and placement.head_overlap_action is 'shift',
% then repeats the grid stage.
%
% Use as:
%   parameters = shift_transducers_outward(parameters, shifts_mm, t1_header)
%
% Input:
%   parameters - PRESTUS parameters after the placement stage (T1 voxels)
%   shifts_mm  - [n_transducers x 1] outward shift [mm]; 0 leaves a transducer in place
%   t1_header  - NIfTI header of the T1 (PixelDimensions)
%
% Output:
%   parameters - with shifted trans_pos / focus_pos and state.head_clearance_shift_mm
%
% See also: CHECK_TRANSDUCER_HEAD_CLEARANCE, PRESTUS_PIPELINE

arguments
    parameters (1,1) struct
    shifts_mm  (:,1) double
    t1_header  (1,1) struct
end

    n = numel(parameters.transducer);
    if numel(shifts_mm) ~= n
        error('PRESTUS:placement:shiftSize', '%d shifts given for %d transducers.', numel(shifts_mm), n);
    end
    vox = double(t1_header.PixelDimensions(1:3));
    vox = vox(:)';
    for ti = 1:n
        if shifts_mm(ti) <= 0
            continue
        end
        tr = parameters.transducer(ti);
        if ~strcmp(tr.type, 'annular')
            error('PRESTUS:placement:shiftMatrix', 'Transducer %d: no automatic shift for matrix arrays.', ti);
        end
        tp = double(tr.trans_pos(:)') .* vox;     % mm
        fp = double(tr.focus_pos(:)') .* vox;
        if norm(fp - tp) == 0
            error('PRESTUS:placement:shiftAxis', 'Transducer %d: trans_pos equals focus_pos; no beam axis.', ti);
        end
        u = (fp - tp) / norm(fp - tp);
        parameters.transducer(ti).trans_pos = (tp - u * shifts_mm(ti)) ./ vox;
        parameters.transducer(ti).focus_pos = (fp - u * shifts_mm(ti)) ./ vox;
        fprintf(['[placement] Transducer %d moved %.1f mm outward: trans_pos [%s] -> [%s], ' ...
                 'focus_pos [%s] -> [%s] (T1 voxels).\n'], ti, shifts_mm(ti), ...
            strjoin(compose('%.1f', tp ./ vox), ' '), strjoin(compose('%.1f', parameters.transducer(ti).trans_pos), ' '), ...
            strjoin(compose('%.1f', fp ./ vox), ' '), strjoin(compose('%.1f', parameters.transducer(ti).focus_pos), ' '));
    end
    parameters.state.head_clearance_shift_mm = shifts_mm(:)';
end
