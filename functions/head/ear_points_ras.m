function [ras, note] = ear_points_ras(m2m_folder, posterior_shift_mm)
% EAR_POINTS_RAS  Ear points from the SimNIBS fiducials, in subject RAS
%
% Reads the preauricular fiducials LPA and RPA that SimNIBS charm writes to
% <m2m_folder>/eeg_positions/Fiducials.csv (subject RAS, mm) and moves each
% one posterior_shift_mm towards posterior (-y in RAS), as PlanTUS does to
% centre its ear no-go zone on the outer ear.
%
% Use as:
%   [ras, note] = ear_points_ras(m2m_folder)
%   [ras, note] = ear_points_ras(m2m_folder, 15)
%
% Input:
%   m2m_folder         - SimNIBS m2m folder of the subject
%   posterior_shift_mm - shift towards posterior [mm] (default 15)
%
% Output:
%   ras  - [n x 3] ear points in subject RAS [mm], LPA then RPA; empty when
%          the fiducials are missing
%   note - why ras is empty ('' otherwise)
%
% See also: EAR_POINTS_GRID, EAR_MASK, TP_EAR_CANDIDATES

arguments
    m2m_folder {mustBeTextScalar}
    posterior_shift_mm (1,1) double = 15
end

    ras = zeros(0, 3);
    note = '';
    f = fullfile(char(m2m_folder), 'eeg_positions', 'Fiducials.csv');
    if ~isfile(f)
        note = sprintf('SimNIBS fiducials not found (%s)', f);
        return
    end

    % Lines: Fiducial,x,y,z,Name
    fid = fopen(f, 'r');
    c = textscan(fid, '%s %f %f %f %s', 'Delimiter', ',', 'CollectOutput', true);
    fclose(fid);
    xyz = c{2};
    names = c{3};
    for nm = {'LPA', 'RPA'}
        i = find(strcmpi(strtrim(names), nm{1}), 1);
        if ~isempty(i) && all(isfinite(xyz(i, :)))
            ras(end + 1, :) = xyz(i, :); %#ok<AGROW>
        end
    end
    if isempty(ras)
        note = sprintf('no LPA/RPA in %s', f);
        return
    end
    ras(:, 2) = ras(:, 2) - posterior_shift_mm;
end
