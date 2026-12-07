function [tic_val, info] = compute_tic(parameters, transducer, Isppa_ref_Wcm2, scale_p, opts)
% COMPUTE_TIC  Cranial Thermal Index (TIC) after IEC 62359, as ITRUSST specifies it
%
%   TIC = W0 / (C_TIC * D_eq)
%       C_TIC = 40 mW/cm   (cranial-bone constant, IEC 62359)
%       W0    = time-averaged emitted acoustic power [mW]
%       D_eq  = equivalent aperture diameter [cm]
%
% ITRUSST (Aubry et al., 2025, section 2.2.2) adapts two inputs to TUS:
%   D_eq  the beam diameter on the outer skull surface (Fig. 1), passed in
%         as opts.Deq_mm (TIC_BEAM_DIAMETER_MM); without it, or when the beam
%         meets no skull, the transducer aperture diameter is used.
%   W0    averaged over the exposure, with an averaging window of at most
%         30 s (see DUTY CYCLE below).
% TI is one of four alternative ITRUSST thermal criteria: TIC_NSR_LEVELS
% gives the exposure time allowed per TI level (Table 1).
%
% W0 MODEL (isolated in the local function estimate_W0_mW below):
%   ITRUSST asks for the measured output power (IEC 62359), normally from the
%   manufacturer. PRESTUS has no measured power, so W0 is MODELLED from
%   the source definition:
%       W0 = sum_i (scale_p * elem_p_amp_i)^2 / (2 rho c) * A_i * ramp * duty_cycle
%   i.e. the plane-wave source intensity of each element (water rho and c
%   from parameters.medium_properties.water) times its projected area.
%   scale_p is the pressure factor of ISPPA targeting (APPLY_ISPPA_SCALING),
%   so W0 belongs to the reported, scaled field. Annular arrays use the ring
%   areas from elem_od_mm / elem_id_mm; other types use the full aperture
%   area with the RMS amplitude (an upper bound for sparse arrays).
%   ramp is the pulse-average / peak intensity factor of a ramped pulse
%   (timing.pulse_ramp_dur, COMPUTE_RAMP_FACTOR); 1 for rectangular pulses.
%   FALLBACK without elem_p_amp: W0 = Isppa_ref * A_aperture * duty_cycle
%   (Isppa_ref is a pulse average, so the ramp is already in it).
%   Isppa_ref is a focal (spatial-peak) intensity, so the fallback
%   overestimates W0 by about the focusing gain and is only an upper bound.
%   info.note records which model ran.
%
% DUTY CYCLE: pulse duty (timing.dc, or pd/pri) times the largest fraction
% of an averaging window that pulse trains (ptd every ptri) fill. The window
% is 30 s, or the exposure when that is shorter (ITRUSST: average over the
% exposure, window at most 30 s). Exposure = timing.ptrd, else one train
% (ptd) when trains do not repeat (no ptri > ptd); unknown otherwise, which
% keeps the 30 s window. 1 (continuous) when nothing is defined.
%
% Use as:
%   [tic_val, info] = compute_tic(parameters, parameters.transducer(1), results.Isppa)
%   [tic_val, info] = compute_tic(parameters, parameters.transducer(1), results.Isppa, scale_p)
%   [tic_val, info] = compute_tic(..., scale_p, 'Deq_mm', deq_mm)
%
% Input:
%   parameters     - PRESTUS parameters (used for the duty cycle)
%   transducer     - a single transducer struct, e.g. parameters.transducer(1)
%   Isppa_ref_Wcm2 - reference spatial-peak pulse-average intensity [W/cm^2]
%   scale_p        - pressure factor of ISPPA targeting (sensor_data.isppa_scale_p);
%                    default 1 (the field as simulated)
%   'Deq_mm'       - beam diameter on the outer skull surface [mm]
%                    (TIC_BEAM_DIAMETER_MM); NaN (default) = aperture diameter
%
% Output:
%   tic_val - cranial thermal index [-], or NaN if inputs are unavailable
%   info    - struct with fields W0_mW, Deq_cm, Deq_source, duty_cycle,
%             window_s, exposure_s, note (provenance)
%
% See also: TIC_BEAM_DIAMETER_MM, TIC_NSR_LEVELS, GET_RISK_LIMITS, ACOUSTIC_ANALYSIS

    arguments
        parameters       (1,1) struct
        transducer       (1,1) struct
        Isppa_ref_Wcm2   (1,1) double
        scale_p          (1,1) double = 1
        opts.Deq_mm      (1,1) double = NaN
    end

    C_TIC   = 40;  % mW/cm  (IEC 62359 cranial constant)
    tic_val = NaN;
    info    = struct('W0_mW', NaN, 'Deq_cm', NaN, 'Deq_source', '', 'duty_cycle', NaN, ...
                     'window_s', NaN, 'exposure_s', NaN, 'note', '');

    % --- equivalent aperture diameter D_eq (ITRUSST: beam at the outer skull surface) ---
    aperture_mm = local_aperture_mm(transducer);
    if isnan(aperture_mm) || aperture_mm <= 0
        info.note = 'TIC unavailable: transducer aperture diameter not found';
        return
    end
    if isfinite(opts.Deq_mm) && opts.Deq_mm > 0
        Deq_mm = opts.Deq_mm;
        info.Deq_source = 'beam at outer skull surface';
    else
        Deq_mm = aperture_mm;
        info.Deq_source = 'transducer aperture';
    end
    Deq_cm = Deq_mm / 10;
    info.Deq_cm = Deq_cm;

    % --- duty cycle (time-average factor over a window of at most 30 s) ---
    [dc, info.window_s, info.exposure_s] = local_duty_cycle(parameters);
    info.duty_cycle = dc;

    % --- emitted time-averaged acoustic power W0 (see W0 MODEL above) ---
    % (emitting area from the transducer aperture, not from D_eq)
    [W0_mW, note] = estimate_W0_mW(parameters, transducer, Isppa_ref_Wcm2, aperture_mm / 10, dc, scale_p);
    info.W0_mW = W0_mW;
    info.note  = note;
    if isnan(W0_mW)
        return
    end

    tic_val = W0_mW / (C_TIC * Deq_cm);
end

% ------------------------------------------------------------------------
function d_mm = local_aperture_mm(tr)
% Equivalent aperture diameter [mm] for annular or matrix transducers.
    d_mm = NaN;
    if ~isfield(tr, 'type') || (~ischar(tr.type) && ~isstring(tr.type)), return; end
    t = char(tr.type);
    if ~isfield(tr, t), return; end
    sub = tr.(t);
    if strcmp(t, 'annular') && isfield(sub, 'elem_od_mm') && ~isempty(sub.elem_od_mm)
        v = sub.elem_od_mm(:);
        d_mm = max(v);                       % outer diameter of the largest ring
    elseif isfield(sub, 'outer_diameter_mm')
        d_mm = sub.outer_diameter_mm;        % matrix / clover arrays
    elseif isfield(sub, 'aperture_diameter_mm')
        d_mm = sub.aperture_diameter_mm;
    end
end

% ------------------------------------------------------------------------
function f = local_ramp_factor(p)
% Pulse-average / peak intensity factor of a ramped pulse (COMPUTE_RAMP_FACTOR,
% as for Ipa in ACOUSTIC_ANALYSIS); 1 without a ramp or a usable timing block.
    f = 1;
    if ~isfield(p, 'timing') || ~isfield(p.timing, 'pulse_ramp_dur') || ~isfield(p.timing, 'pd')
        return
    end
    r = p.timing.pulse_ramp_dur;
    if ~isnumeric(r) || ~isscalar(r) || ~(r > 0)
        return
    end
    shape = "tukey";                           % default shape, as ACOUSTIC_ANALYSIS
    if isfield(p.timing, 'pulse_ramp_shape') && ~isempty(p.timing.pulse_ramp_shape)
        shape = string(p.timing.pulse_ramp_shape);
    end
    try
        f = compute_ramp_factor(p.timing.pd, r, shape);
    catch
        f = 1;
    end
end

% ------------------------------------------------------------------------
function [dc, window_s, exposure_s] = local_duty_cycle(p)
% Time-average factor in [0,1] over the ITRUSST averaging window: pulse duty
% (dc, or pd/pri) times the largest fraction of the window that pulse trains
% (ptd every ptri) fill. Window = min(30 s, exposure). Defaults to 1
% (continuous) when no pulsing is defined.
    MAX_WINDOW_S = 30;   % ITRUSST: averaging window at most 30 s (skull diffusion time)
    dc = 1; window_s = MAX_WINDOW_S; exposure_s = NaN;
    srcs = {};
    if isfield(p, 'timing')  && isstruct(p.timing),  srcs{end+1} = p.timing;  end
    if isfield(p, 'thermal') && isstruct(p.thermal), srcs{end+1} = p.thermal; end
    for i = 1:numel(srcs)
        s = srcs{i};
        pulse = local_ratio(s, 'pd', 'pri');
        if isfield(s, 'dc') && isnumeric(s.dc) && isscalar(s.dc) && s.dc > 0 && s.dc <= 1
            pulse = s.dc;
        end
        if isnan(pulse), continue; end
        exposure_s = local_exposure_s(s);   % NaN: window stays 30 s
        if isfinite(exposure_s)
            window_s = min(MAX_WINDOW_S, exposure_s);
        end
        dc = pulse * local_train_fraction(s, window_s);
        return
    end
end

% ------------------------------------------------------------------------
function e = local_exposure_s(s)
% Exposure duration [s]: ptrd (pulse trains repeated for ptrd); else one
% train (ptd) when trains do not repeat (no ptri > ptd); NaN otherwise
% (repeating trains of unknown total duration).
    e = NaN;
    if local_pos(s, 'ptrd')
        e = double(s.ptrd);
    elseif local_pos(s, 'ptd') && ~(local_pos(s, 'ptri') && s.ptri > s.ptd)
        e = double(s.ptd);
    end
end

function tf = local_pos(s, f)
    tf = isfield(s, f) && isnumeric(s.(f)) && isscalar(s.(f)) && s.(f) > 0;
end

% ------------------------------------------------------------------------
function f = local_train_fraction(s, window_s)
% Largest fraction of a window_s window that trains of length ptd, repeated
% every ptri, fill (the window starts at a train onset). 1 when trains are
% undefined or fill their whole interval.
    f = 1;
    if ~(isfield(s, 'ptd') && isfield(s, 'ptri')), return; end
    ptd = double(s.ptd); ptri = double(s.ptri);
    if ~(isscalar(ptd) && isscalar(ptri) && ptd > 0 && ptri > ptd), return; end
    n_full = floor(window_s / ptri);
    on_s = n_full * ptd + min(ptd, window_s - n_full * ptri);
    f = min(1, on_s / window_s);
end

% ------------------------------------------------------------------------
function r = local_ratio(s, num, den)
% s.(num)/s.(den) when both are positive scalars and the ratio is in (0,1].
    r = NaN;
    if isfield(s, num) && isfield(s, den) && isnumeric(s.(num)) && isnumeric(s.(den)) ...
            && isscalar(s.(num)) && isscalar(s.(den)) && s.(den) > 0
        cand = s.(num) / s.(den);
        if cand > 0 && cand <= 1, r = cand; end
    end
end

% ------------------------------------------------------------------------
function [W0_mW, note] = estimate_W0_mW(parameters, tr, Isppa_Wcm2, Deq_cm, dc, scale_p)
% Estimate time-averaged emitted acoustic power [mW]. See W0 MODEL in the
% header: this is the single place to refine the power model.
    W0_mW = NaN;
    if isnan(Deq_cm) || isnan(dc)
        note = 'insufficient inputs for W0 estimate';
        return
    end
    P_pulse_W = local_source_power_W(parameters, tr, Deq_cm, scale_p);
    if ~isnan(P_pulse_W)
        % elem_p_amp is the peak amplitude: a ramp lowers the pulse-average power
        W0_mW = P_pulse_W * local_ramp_factor(parameters) * dc * 1000;
        note  = 'W0 modelled (not measured): source intensity (elem_p_amp^2/2rhoc, ISPPA-scaled) * element area * ramp * duty_cycle';
        return
    end
    if isnan(Isppa_Wcm2)
        note = 'insufficient inputs for W0 estimate';
        return
    end
    area_cm2   = pi * (Deq_cm / 2)^2;             % geometric aperture area [cm^2]
    W0_pulse_W = Isppa_Wcm2 * area_cm2;           % pulse-average power [W] (upper bound)
    W0_mW      = W0_pulse_W * dc * 1000;          % time-averaged power [mW]
    note = 'W0 modelled (not measured): Isppa_peak * aperture_area * duty_cycle (fallback without elem_p_amp; upper bound)';
end

% ------------------------------------------------------------------------
function P_W = local_source_power_W(parameters, tr, Deq_cm, scale_p)
% Pulse-average emitted power [W] from the source pressure amplitude(s):
% plane-wave intensity p^2/(2 rho c) per element times its projected area.
% NaN when elem_p_amp is unavailable.
    P_W = NaN;
    t = char(tr.type);
    if ~isfield(tr, t) || ~isstruct(tr.(t))
        return
    end
    g = tr.(t);
    if ~isfield(g, 'elem_p_amp') || ~isnumeric(g.elem_p_amp) || isempty(g.elem_p_amp) ...
            || any(~isfinite(g.elem_p_amp(:)))
        return
    end
    amp = double(g.elem_p_amp(:)) * scale_p;

    rho = 994; c = 1500;                          % config_default water
    if isfield(parameters, 'medium_properties') && isfield(parameters.medium_properties, 'water')
        w = parameters.medium_properties.water;
        if isfield(w, 'density')     && isnumeric(w.density)     && isscalar(w.density),     rho = w.density;     end
        if isfield(w, 'sound_speed') && isnumeric(w.sound_speed) && isscalar(w.sound_speed), c   = w.sound_speed; end
    end

    area_m2 = [];
    if strcmp(t, 'annular') && isfield(g, 'elem_od_mm') && ~isempty(g.elem_od_mm)
        od = double(g.elem_od_mm(:));
        id = zeros(size(od));
        if isfield(g, 'elem_id_mm') && numel(g.elem_id_mm) == numel(od)
            id = double(g.elem_id_mm(:));
        end
        area_m2 = pi/4 * max(od.^2 - id.^2, 0) * 1e-6;    % ring areas [m^2]
    end
    if isempty(area_m2) || (numel(amp) ~= 1 && numel(amp) ~= numel(area_m2))
        % whole aperture, mean-square amplitude
        area_m2 = pi * (Deq_cm / 2)^2 * 1e-4;
        amp = sqrt(mean(amp.^2));
    end
    P_W = sum(amp.^2 / (2 * rho * c) .* area_m2);
end
