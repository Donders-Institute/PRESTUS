function [pts, note] = ear_points_grid(parameters, planimg, posterior_shift_mm)
% EAR_POINTS_GRID  Ear points from the SimNIBS fiducials, in simulation-grid voxels
%
% Reads the preauricular fiducials LPA and RPA that SimNIBS charm writes to
% m2m_sub-XXX/eeg_positions/Fiducials.csv (subject RAS, mm), moves each one
% posterior_shift_mm towards posterior (-y in RAS), as PlanTUS does to centre
% its ear no-go zone on the outer ear, and maps the points to the simulation
% grid like the transducer positions: RAS -> T1 voxel (planimg.t1_header)
% -> grid voxel (planimg.transf).
%
% Use as:
%   [pts, note] = ear_points_grid(parameters, planimg)
%   [pts, note] = ear_points_grid(parameters, planimg, 15)
%
% Input:
%   parameters         - PRESTUS config (path.seg, subject_id)
%   planimg            - planning image struct with t1_header (Transform.T)
%                        and transf (T1 voxel -> grid, row-vector convention)
%   posterior_shift_mm - shift towards posterior [mm] (default 15)
%
% Output:
%   pts  - [n x 3] ear points in grid voxels (1-based), LPA then RPA;
%          empty when the fiducials or the transforms are missing
%   note - why pts is empty ('' otherwise)
%
% See also: EAR_POINTS_RAS, EAR_MASK, CHECK_TRANSDUCER_HEAD_CLEARANCE, RAS_TO_VOXEL, AFFINE_APPLY_PTS

arguments
    parameters (1,1) struct
    planimg    (1,1) struct
    posterior_shift_mm (1,1) double = 15
end

    pts = zeros(0, 3);
    if ~isfield(planimg, 'transf') || isempty(planimg.transf) || ...
            ~isfield(planimg, 't1_header') || ~isfield(planimg.t1_header, 'Transform')
        note = 'no T1-to-grid transform (needs a layered 3D head model)';
        return
    end
    seg = '';
    if isfield(parameters, 'path') && isfield(parameters.path, 'seg'), seg = char(parameters.path.seg); end
    sid = 0;
    if isfield(parameters, 'subject_id'), sid = parameters.subject_id; end
    [ras, note] = ear_points_ras(fullfile(seg, sprintf('m2m_sub-%03d', sid)), posterior_shift_mm);
    if isempty(ras)
        return
    end
    pts = affine_apply_pts(ras_to_voxel(ras, planimg.t1_header), planimg.transf);
end
