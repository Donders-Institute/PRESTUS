function [types, forced_itp] = acoustic_nifti_types(io, timing_has_pd, has_Ita)
% ACOUSTIC_NIFTI_TYPES  Continuous acoustic maps NIFTI_ACOUSTIC writes, from the io.save_* flags
%
% Each map has a flag (default on): io.save_Itp, io.save_Ipa, io.save_Ita,
% io.save_MI, io.save_pressure. Ipa also needs timing.pd (without it Ipa
% equals Itp) and Ita needs an Ita volume. The T1 overlay plot shows Ipa, or
% Itp when there is no Ipa map, so Itp is written whenever Ipa is not, even
% with io.save_Itp off.
%
% Use as:
%   [types, forced_itp] = acoustic_nifti_types(parameters.io, timing_has_pd, has_Ita)
%
% Input:
%   io            - parameters.io struct
%   timing_has_pd - true when parameters.timing.pd is set
%   has_Ita       - true when an Ita volume was computed
%
% Output:
%   types      - string row, subset of ["Itp" "Ipa" "Ita" "MI" "pressure"] in that order
%   forced_itp - true when Itp is written although io.save_Itp is off
%
% See also: NIFTI_ACOUSTIC, SHOULD_SAVE_OUTPUT

arguments
    io            (1,1) struct
    timing_has_pd (1,1) logical
    has_Ita       (1,1) logical
end

    want.Itp      = should_save_output(io, 'save_Itp');
    want.Ipa      = timing_has_pd && should_save_output(io, 'save_Ipa');
    want.Ita      = has_Ita && should_save_output(io, 'save_Ita');
    want.MI       = should_save_output(io, 'save_MI');
    want.pressure = should_save_output(io, 'save_pressure');

    forced_itp = ~want.Itp && ~want.Ipa;
    want.Itp   = want.Itp || forced_itp;

    order = ["Itp" "Ipa" "Ita" "MI" "pressure"];
    keep  = arrayfun(@(t) want.(char(t)), order);
    types = order(keep);
end
