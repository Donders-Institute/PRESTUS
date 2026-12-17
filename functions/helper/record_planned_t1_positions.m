function parameters = record_planned_t1_positions(parameters)
% RECORD_PLANNED_T1_POSITIONS  Keep the placed positions as T1 voxels before the grid stage
%
% PRESTUS_PIPELINE calls this after the placement stage: the grid stage
% replaces transducer(i).trans_pos / focus_pos with simulation-grid indices,
% so the planned T1 voxels are kept in state.planned_trans_t1_vox /
% planned_focus_t1_vox ([N x 3], [] when any transducer lacks a position) for
% TARGETING_ANALYSIS, NIFTI_TRANSDUCER and the acoustic sidecar.
%
% In free water (simulation.medium 'water') there is no T1: the positions
% are grid indices (a post-hoc water run inherits them from its head run), so
% nothing is recorded and inherited values are removed.
%
% Use as:
%   parameters = record_planned_t1_positions(parameters)
%
% Input:
%   parameters - PRESTUS parameters after the placement stage
%
% Output:
%   parameters - with state.planned_trans_t1_vox / planned_focus_t1_vox set
%                (or removed in free water)
%
% See also: PRESTUS_PIPELINE, POSTHOC_WATER_PARAMETERS, TARGETING_ANALYSIS

    fields = {'planned_trans_t1_vox', 'planned_focus_t1_vox'};
    if isfield(parameters, 'simulation') && isfield(parameters.simulation, 'medium') && ...
            strcmp(char(parameters.simulation.medium), 'water')
        if isfield(parameters, 'state')
            parameters.state = rmfield(parameters.state, ...
                intersect(fieldnames(parameters.state), fields));
        end
        return
    end
    parameters.state.(fields{1}) = planned_positions(parameters, 'trans_pos');
    parameters.state.(fields{2}) = planned_positions(parameters, 'focus_pos');
end

function pos = planned_positions(parameters, field)
% [N x 3] transducer(i).<field> for all transducers; [] when any is unset.
    pos = [];
    if ~isfield(parameters, 'transducer') || ~isfield(parameters.transducer, field)
        return
    end
    for ti = 1:numel(parameters.transducer)
        v = parameters.transducer(ti).(field);
        if ~isnumeric(v) || numel(v) ~= 3
            pos = [];
            return
        end
        pos(ti, :) = double(v(:)'); %#ok<AGROW>
    end
end
