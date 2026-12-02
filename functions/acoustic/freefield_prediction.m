function [isppa_wcm2, method] = freefield_prediction(parameters)
% FREEFIELD_PREDICTION  Analytical free-water ISPPA at the configured drive
%
% Predicts the free-water spatial-peak ISPPA the transducer produces at its
% configured drive (elem_p_amp, elem_phase_rad) from the Rayleigh integral,
% without a simulation. The prediction is reported next to the free-water
% value of the run (FREEFIELD_LEVELS), and in its place when the run has no
% free-water baseline. It is never used to rescale results: the ideal-piston
% source model deviates from the k-Wave source, most on the beam axis and in
% the near field.
%
%   annular  on-axis peak (RAYLEIGH_AXIAL_INTENSITY), with per-element drive
%   matrix   peak in the plane through the steering target, normal to the
%            beam axis (MATRIX_FOCAL_PEAK), with the steering correction the
%            source applies (CREATE_MATRIX_KARRAY); not for clover layouts or
%            calibrated phase overrides
%
% Runs with several transducers get no prediction: their joint field is not
% the sum of single-transducer peaks.
%
% Use as:
%   [isppa_wcm2, method] = freefield_prediction(parameters)
%
% Input:
%   parameters - PRESTUS config: transducer (one), medium_properties.water,
%                and for matrix arrays grid.resolution_mm
%
% Output:
%   isppa_wcm2 - predicted free-water ISPPA [W/cm^2]; NaN when no prediction
%   method     - 'rayleigh_annular', 'rayleigh_matrix', or 'none'
%
% See also: FREEFIELD_LEVELS, RAYLEIGH_AXIAL_INTENSITY, MATRIX_FOCAL_PEAK

arguments
    parameters (1,1) struct
end

    isppa_wcm2 = NaN;
    method     = 'none';
    if ~isfield(parameters, 'transducer') || numel(parameters.transducer) ~= 1 || ...
            ~isfield(parameters.transducer, 'type') || ~ischar(parameters.transducer.type) || ...
            ~isfield(parameters, 'medium_properties') || ~isfield(parameters.medium_properties, 'water')
        return
    end
    tr  = parameters.transducer;
    rho = parameters.medium_properties.water.density;
    c   = parameters.medium_properties.water.sound_speed;

    switch tr.type
        case 'annular'
            [isppa_wcm2, method] = predict_annular(parameters, tr, rho, c);
        case 'matrix'
            [isppa_wcm2, method] = predict_matrix(parameters, tr, rho, c);
    end
end

function [isppa, method] = predict_annular(parameters, tr, rho, c)
    isppa = NaN; method = 'none';
    ann = tr.annular;
    need = {'elem_n', 'elem_id_mm', 'elem_od_mm', 'curv_radius_mm', 'elem_p_amp'};
    if ~all(isfield(ann, need)) || isempty(ann.elem_p_amp)
        return
    end
    n = ann.elem_n;
    if isfield(ann, 'elem_phase_rad') && numel(ann.elem_phase_rad) == n
        phases = reshape(ann.elem_phase_rad, 1, []);
    elseif isfield(ann, 'elem_phase_deg') && numel(ann.elem_phase_deg) == n
        phases = reshape(ann.elem_phase_deg, 1, []) * pi / 180;
    else
        return
    end
    amp = reshape(double(ann.elem_p_amp), 1, []);
    if isscalar(amp); amp = repmat(amp, 1, n); end
    if numel(amp) ~= n || any(~isfinite(amp))
        return
    end
    velocity = amp / (rho * c);   % plane-wave surface velocity [m/s]

    % Coarse axial scan from the apex, then a fine scan around its peak
    z_max = 2 * ann.curv_radius_mm;
    if isfield(tr, 'focal_distance_bowl') && isnumeric(tr.focal_distance_bowl) && ...
            isscalar(tr.focal_distance_bowl) && isfinite(tr.focal_distance_bowl)
        z_max = max(z_max, tr.focal_distance_bowl + 30);
    end
    p = struct('transducer', tr, 'medium_properties', parameters.medium_properties);
    z = (1:0.5:z_max)';
    I = rayleigh_axial_intensity(phases, velocity, p, z);
    [~, j] = max(I);
    z_fine = (max(z(1), z(j) - 1):0.02:min(z(end), z(j) + 1))';
    isppa  = max(rayleigh_axial_intensity(phases, velocity, p, z_fine));
    method = 'rayleigh_annular';
end

function [isppa, method] = predict_matrix(parameters, tr, rho, c)
    isppa = NaN; method = 'none';
    mx = tr.matrix;
    if (isfield(mx, 'is_clover_setup') && isequal(mx.is_clover_setup, true)) || ...
            (isfield(mx, 'elem_phase_override_deg') && ~isempty(mx.elem_phase_override_deg))
        return   % the Rayleigh model steers geometrically on the plain layout
    end
    if ~isfield(mx, 'elem_p_amp') || isempty(mx.elem_p_amp) || ...
            ~all(isfield(tr, {'trans_pos', 'focus_pos'})) || numel(tr.trans_pos) ~= 3 || ...
            numel(tr.focus_pos) ~= 3 || ~isfield(parameters, 'grid') || ...
            ~isfield(parameters.grid, 'resolution_mm')
        return
    end
    % Transducer frame, beam along +z (as CREATE_MATRIX_KARRAY assumes)
    target_mm = (double(tr.focus_pos(:)') - double(tr.trans_pos(:)')) * parameters.grid.resolution_mm;

    % Drive of the simulated source: CREATE_MATRIX_KARRAY records steering_k
    % once it has applied the steering correction to elem_p_amp
    amp = double(mx.elem_p_amp(1));
    if ~isfield(mx, 'steering_k')
        use_sc = ~isfield(mx, 'use_steering_correction') || isempty(mx.use_steering_correction) || ...
            isequal(mx.use_steering_correction, true);
        if use_sc && isfield(mx, 'steering_correction') && isstruct(mx.steering_correction)
            amp = amp * steering_correction_factor(mx.steering_correction, target_mm);
        end
    end
    tr.matrix.elem_p_amp = amp;
    T = matrix_focal_peak(parameters, tr, target_mm);
    isppa  = T.peak_pressure_pa(1)^2 / (2 * rho * c) * 1e-4;
    method = 'rayleigh_matrix';
end
