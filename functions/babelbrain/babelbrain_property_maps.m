function babelbrain_property_maps(parameters, planimg, kwave_medium, bb_medium)
% BABELBRAIN_PROPERTY_MAPS  Write the acoustic property maps of a BabelBrain run
%
% The medium stage writes the PRESTUS property maps before the acoustic stage.
% BabelBrain simulates its own medium: on the label path, step interfaces from
% the tissue labels (no headmodel.smooth_properties); with a ct_mapping, its own
% HU conversion. This rewrites sound_speed, density, alpha_coeff and alpha_power
% of the run (nii/properties/*_T1w<affix>) from the medium BabelBrain simulated,
% inside its domain; outside it the PRESTUS values stay. Attenuation is
% BabelBrain's value at the drive frequency, written as alpha_coeff for the
% run's alpha_power map. Thermal property maps are not touched.
%
% Use as:
%   babelbrain_property_maps(parameters, planimg, kwave_medium, bb_medium)
%
% Input:
%   parameters   - PRESTUS config struct
%   planimg      - planning image struct (as for NIFTI_MEDIUM_PROPERTIES)
%   kwave_medium - PRESTUS medium struct of the run (values outside BabelBrain's domain)
%   bb_medium    - sensor_data.babelbrain_medium from READ_BABELBRAIN_OUTPUT:
%                  in_domain, density [kg/m^3], sound_speed [m/s], alpha_np [Np/m]
%
% See also: READ_BABELBRAIN_OUTPUT, NIFTI_MEDIUM_PROPERTIES, ACOUSTIC_STAGE

arguments
    parameters   (1,1) struct
    planimg      (1,1) struct
    kwave_medium (1,1) struct
    bb_medium    (1,1) struct
end

in = bb_medium.in_domain;
sz = size(in);
f_mhz = parameters.transducer(1).freq_hz / 1e6;
med = struct();
med.sound_speed = replace_in(full_map(kwave_medium.sound_speed, sz), in, bb_medium.sound_speed);
med.density     = replace_in(full_map(kwave_medium.density, sz), in, bb_medium.density);
y = full_map(kwave_medium.alpha_power, sz);
a = full_map(kwave_medium.alpha_coeff, sz);
a(in) = double(bb_medium.alpha_np(in)) * 20 / log(10) / 100 ./ f_mhz .^ y(in);   % Np/m -> dB/(cm MHz^y) at f0
med.alpha_coeff = a;
med.alpha_power = y;

p_ = parameters;
p_.io.overwrite_files = 'force';   % replaces this run's medium-stage maps
m2m_folder = fullfile(parameters.path.seg, sprintf('m2m_sub-%03d', parameters.subject_id));
nifti_medium_properties(p_, planimg, med, m2m_folder);
fprintf('[babelbrain_property_maps] Property maps rewritten from BabelBrain''s medium (%d voxels in its domain).\n', nnz(in));
end


function v = full_map(v, sz)
v = double(v);
if isscalar(v)
    v = repmat(v, sz);
end
end


function v = replace_in(v, in, w)
v(in) = double(w(in));
end
