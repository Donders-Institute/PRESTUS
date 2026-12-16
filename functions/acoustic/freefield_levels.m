function [scaled, drive, source] = freefield_levels(provenance, sensor_data, prediction)
% FREEFIELD_LEVELS  Free-water ISPPA of the reported field and at the simulated drive
%
% scaled: free-water ISPPA [W/cm^2] the reported field corresponds to (the
%         transducer.target_isppa_wcm2 level when results were rescaled);
%         written to the results CSV as freefield_isppa_wcm2.
% drive:  free-water ISPPA at the simulated drive, before rescaling; written as
%         freefield_isppa_drive_wcm2. Equal to scaled when nothing was rescaled.
% source: where the value comes from; written as freefield_source.
%
% The value is the run's free-water reference (ISPPA_BASELINE), in this order:
%   kwave_simulation, jwave_water_sim, babelbrain_water_sim  free-water simulation
%   acoustic_input       sidecar of a reused pressure map
%   library_kwave        library drive calibrated against k-Wave
%   library_analytical   library drive fitted to the analytical model only
%   library              library entry without that record
% Without any of these, the analytical prediction (FREEFIELD_PREDICTION) is
% used: source 'rayleigh_annular' or 'rayleigh_matrix'. Without a prediction
% either, both levels are NaN and the source is 'none'.
%
% k-Wave / jwave: acoustic_provenance.freefield_isppa_wcm2 holds the drive value
% and APPLY_ISPPA_SCALING records the pressure factor in sensor_data.isppa_scale_p.
% BabelBrain: the wrapper rescales the field itself, sets the provenance value to
% the target, and keeps the drive value in sensor_data.amp_calibration.
%
% Use as:
%   [scaled, drive, source] = freefield_levels(acoustic_provenance, sensor_data)
%   [scaled, drive, source] = freefield_levels(acoustic_provenance, sensor_data, prediction)
%
% Input:
%   prediction - optional struct with isppa_wcm2 and method (FREEFIELD_PREDICTION)
%
% See also: ISPPA_BASELINE, FREEFIELD_PREDICTION, APPLY_ISPPA_SCALING, ACOUSTIC_ANALYSIS

arguments
    provenance  (1,1) struct
    sensor_data (1,1) struct
    prediction  (1,1) struct = struct('isppa_wcm2', NaN, 'method', 'none')
end

scaled = NaN; drive = NaN; source = 'none';

if isfield(sensor_data, 'amp_calibration') && isstruct(sensor_data.amp_calibration) && ...
        isfield(sensor_data.amp_calibration, 'achieved_freewater_isppa_wcm2') && ...
        is_finite_scalar(sensor_data.amp_calibration.achieved_freewater_isppa_wcm2) && ...
        isfield(provenance, 'freefield_isppa_wcm2') && is_finite_scalar(provenance.freefield_isppa_wcm2)
    scaled = provenance.freefield_isppa_wcm2;
    drive  = sensor_data.amp_calibration.achieved_freewater_isppa_wcm2;
    source = '';
    if isfield(provenance, 'freefield_source')
        source = provenance.freefield_source;
    end
    source = known_source(source, 'babelbrain_water_sim');
    return
end

[baseline, source] = isppa_baseline(provenance);
if isfinite(baseline)
    drive  = baseline;
    source = known_source(library_source(source, provenance), 'unknown');
elseif isfield(prediction, 'isppa_wcm2') && is_finite_scalar(prediction.isppa_wcm2) && ...
        prediction.isppa_wcm2 > 0
    drive  = prediction.isppa_wcm2;
    source = char(prediction.method);
else
    source = 'none';
    return
end

scale_p = 1;
if isfield(sensor_data, 'isppa_scale_p') && is_finite_scalar(sensor_data.isppa_scale_p)
    scale_p = sensor_data.isppa_scale_p;
end
scaled = drive * scale_p^2;
end

function source = library_source(source, provenance)
% Split 'library' by whether the entry's drive was calibrated against k-Wave
if ~strcmp(source, 'library') || ~isfield(provenance, 'tx_calibration') || ...
        ~isstruct(provenance.tx_calibration) || ...
        ~isfield(provenance.tx_calibration, 'amp_kwave_calibrated')
    return
end
cal = provenance.tx_calibration.amp_kwave_calibrated;
if (islogical(cal) || isnumeric(cal)) && isscalar(cal)
    if cal
        source = 'library_kwave';
    else
        source = 'library_analytical';
    end
end
end

function source = known_source(source, fallback)
if isempty(source)
    source = fallback;
end
source = char(source);
end

function tf = is_finite_scalar(x)
tf = isnumeric(x) && isscalar(x) && isfinite(x);
end
