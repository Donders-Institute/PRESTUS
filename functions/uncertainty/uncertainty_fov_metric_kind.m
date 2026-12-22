function kind = uncertainty_fov_metric_kind(name)
% UNCERTAINTY_FOV_METRIC_KIND  How a metric is judged in a partial acoustic FOV
%
% Use as:
%   kind = uncertainty_fov_metric_kind(name)
%
% Input:
%   name - metrics-table column name
%
% Output:
%   kind - 'value' (intensity, pressure, MI, temperature rise, thermal dose,
%          TIC, free-field ISPPA: compared by value) | 'rise' (absolute
%          temperature, maxT* and endT*: compared by the rise above the
%          tissue's baseline) | 'geometry' (everything else: focal position,
%          distance, size, and volume, grid indices, air-cavity descriptors,
%          identifiers)
%
% UNCERTAINTY_FOV_MISMATCH certifies 'value' and 'rise' metrics for the bound
% variants when the default medium's two runs agree. It never certifies
% 'geometry' metrics: they locate the peak or its half-maximum extent, and a
% bound that moves or splits the focus can make the partial FOV find another
% peak although the default medium agreed exactly (Ernie, frontal pose,
% Trans-L: focal distance 30-43 % and axial FWHM 91 % off; 2026-12-22).
% A small change of an absolute temperature (37.2 vs. 37.3 deg C) is a large
% change of its rise, so temperatures are compared by their rise.
%
% See also: UNCERTAINTY_FOV_MISMATCH, UNCERTAINTY_FOV_BASELINE

magnitude = '^(Isppa|Ispta|Isptp|Ipa|MI|Psptp|Ptp|P|riseT|riseT37|rise|maxT|endT|CEM43|maxCEM43|maxCEM43end|TIC|freefield_isppa)($|_)';
geometric = '(_mm|_mm3|_vox|_vox_\d+|_radius|_s|_flag|_frac\w*)$';
if isempty(regexp(name, magnitude, 'once')) || ~isempty(regexp(name, geometric, 'once'))
    kind = 'geometry';
elseif ~isempty(regexp(name, '^(maxT|endT)($|_)', 'once'))
    kind = 'rise';
else
    kind = 'value';
end
end
