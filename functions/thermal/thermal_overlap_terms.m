function ov = thermal_overlap_terms(sched, source_freq, source_tx, phase_model, opts)
% THERMAL_OVERLAP_TERMS  Interference of heat sources whose pulses partly overlap
%
% Two heat sources at one frequency that are on at the same time interfere:
% while both are on, the heat source is |P_a + P_b e^(i theta)|^2 instead of
% |P_a|^2 + |P_b|^2, which adds the interference term
%
%   X(theta) = 2 Re(P_a conj(P_b) e^(-i theta)) = cos(theta) A + sin(theta) B,
%   A = 2 Re(P_a conj(P_b)),  B = 2 Im(P_a conj(P_b))
%
% A and B are fields (COMBINE_ASYNC_INTENSITY); this function says in which
% segments of the schedule each pair is on together, and with which phase
% theta. Sources of one firing group (same SourceTx) fire together by design
% and are summed when combined, so they never form a pair here; nor do sources
% at different frequencies, whose cross terms average out.
%
% theta, the phase of source b's carrier relative to the simulated fields:
%   'clock' - the channels share one clock: the carriers keep the phases they
%             were simulated with during every pulse; theta = 0.
%   'burst' - each pulse starts its carrier at its own onset (burst mode
%             triggered per pulse): theta = -2*pi*f*(t_on_b - t_on_a), with
%             t_on the onsets of the two pulses that overlap.
%
% Pulse-average intensity of the combined pulse (ITRUSST reporting consensus,
% Martin et al. 2024, Eq. 7: pressure-squared integral / (pulse duration x Z),
% with the pulse duration the continuous on-time; IEC 62127-1's 1.25 x
% (t90 - t10) duration would be shorter for partly overlapping pulses). Acoustics is linear, so with pulse envelopes
% a_a(t), a_b(t) the time integral of the instantaneous intensity over the
% combined pulse (first onset of the pair to last offset, duration T) is
%
%   PII = [|P_a|^2 Ea + |P_b|^2 Eb + Re(C e^(-i theta)) Eab] / (2 rho c),
%   Ea = int a_a^2 dt,  Eb = int a_b^2 dt,  Eab = int a_a a_b dt,  C = 2 P_a conj(P_b)
%
% and Ipa = PII / T. The weights wa = Ea/T, wb = Eb/T and wab = Eab/T are
% computed here from one representative pulse pair (the pulses are periodic, so
% every pair has the same geometry) with each source's ramp
% (timing.pulse_ramp_dur, pulse_ramp_shape); COMBINE_ASYNC_INTENSITY applies
% them. Ramped pulses also scale the interference heat: while both are on, the
% heat source gains X(theta) times cross_eta = Eab / T_both, the mean product of
% the two envelopes over the time both are on (1 for rectangular pulses).
%
% Use as:
%   ov = thermal_overlap_terms(sched, source_freq, source_tx, phase_model)
%   ov = thermal_overlap_terms(..., RampDur=r, RampShape='linear', IpaScale=s)
%
% Input:
%   sched       - struct from THERMAL_SCHEDULE (t0, dur, active, source(i).pulse_windows,
%                 pulse_model)
%   source_freq - [1 x n_sources] frequency of each source [Hz]
%   source_tx   - [1 x n_sources] transducer whose windows each source follows
%   phase_model - 'clock' or 'burst'
%
% Output:
%   ov - struct with fields
%     pairs   [K x 2] source indices of each interfering pair (a < b)
%     active  [S x K] logical, both sources of the pair on in the segment
%     theta   [S x K] phase of source b relative to source a [rad] (NaN when not both on)
%     cos_w, sin_w [S x K] weights of the fields A and B (0 when not both on)
%     thetas  {1 x K} distinct phases of each pair (for peak pressures)
%     pulse   [K x 1] struct: wa, wb, wab (pulse-average weights, already divided
%             by IpaScale), t_union [s] (combined pulse duration), cross_eta
%   opts.RampDur   - ramp per pulse edge [s] (timing.pulse_ramp_dur; default 0)
%   opts.RampShape - 'tukey' (default) or 'linear' (timing.pulse_ramp_shape)
%   opts.IpaScale  - factor ACOUSTIC_ANALYSIS later applies to Ipa (the ramp factor
%                    of timing.pd, COMPUTE_RAMP_FACTOR); the weights are divided by it
%
% See also: THERMAL_SCHEDULE, COMBINE_ASYNC_INTENSITY, THERMAL_SIMULATION

arguments
    sched        (1,1) struct
    source_freq  (1,:) double
    source_tx    (1,:) double
    phase_model  (1,:) char {mustBeMember(phase_model, {'clock', 'burst'})}
    opts.RampDur   (1,1) double {mustBeNonnegative} = 0
    opts.RampShape (1,:) char {mustBeMember(opts.RampShape, {'linear', 'tukey'})} = 'tukey'
    opts.IpaScale  (1,1) double {mustBePositive} = 1
end

n = size(sched.active, 2);
S = size(sched.active, 1);
pairs = zeros(0, 2);
for a = 1:n
    for b = a+1:n
        same_f = isfinite(source_freq(a)) && isfinite(source_freq(b)) && ...
                 abs(source_freq(a) - source_freq(b)) <= 1e-6 * max(source_freq(a), source_freq(b));
        if same_f && source_tx(a) ~= source_tx(b) && any(sched.active(:, a) & sched.active(:, b))
            pairs(end+1, :) = [a, b]; %#ok<AGROW>
        end
    end
end
K = size(pairs, 1);
ov = struct('pairs', pairs, 'active', false(S, K), 'theta', NaN(S, K), ...
            'cos_w', zeros(S, K), 'sin_w', zeros(S, K), 'thetas', {cell(1, K)}, ...
            'pulse', struct('wa', {}, 'wb', {}, 'wab', {}, 't_union', {}, 'cross_eta', {}));
if K == 0
    return
end
if isfield(sched, 'pulse_model') && strcmp(sched.pulse_model, 'train_averaged')
    error('thermal_overlap_terms:trainAveraged', ...
        ['Sources %d and %d partly overlap at one frequency, which needs the pulses resolved: ' ...
         'set thermal.pulse_model to ''pulse_resolved''.'], pairs(1, 1), pairs(1, 2));
end

mid = sched.t0 + sched.dur / 2;
for kk = 1:K
    a = pairs(kk, 1); b = pairs(kk, 2);
    on = sched.active(:, a) & sched.active(:, b);
    ov.active(:, kk) = on;
    switch phase_model
        case 'clock'
            th = zeros(nnz(on), 1);
        case 'burst'
            ta = pulse_onset(sched.source(a).pulse_windows, mid(on));
            tb = pulse_onset(sched.source(b).pulse_windows, mid(on));
            th = wrap(-2 * pi * source_freq(a) * (tb - ta));
    end
    ov.theta(on, kk) = th;
    ov.thetas{kk} = uniquetol(th(:)', 1e-9);
    % envelope integrals of one representative pulse pair (the first time both are on)
    t_mid = mid(find(on, 1));
    wa_ = pulse_window(sched.source(a).pulse_windows, t_mid);
    wb_ = pulse_window(sched.source(b).pulse_windows, t_mid);
    pw = pair_weights(wa_, wb_, opts.RampDur, opts.RampShape);
    ov.cos_w(on, kk) = cos(th) * pw.cross_eta;     % interference heat, scaled by the envelopes
    ov.sin_w(on, kk) = sin(th) * pw.cross_eta;
    ov.pulse(kk, 1) = struct('wa', pw.Ea / pw.T / opts.IpaScale, 'wb', pw.Eb / pw.T / opts.IpaScale, ...
        'wab', pw.Eab / pw.T / opts.IpaScale, 't_union', pw.T, 'cross_eta', pw.cross_eta);
end
end

% -------------------------------------------------------------------------
function w = pulse_window(windows, t)
% Row [start end] of the pulse that contains t
    idx = discretize(t, [windows(:, 1); Inf]);
    w = windows(idx, :);
end

function pw = pair_weights(wa, wb, ramp_dur, ramp_shape)
% Envelope integrals over the combined pulse [min onset, max offset] by
% trapezoidal quadrature (exact for rectangular pulses up to the sampling of the edges)
    t0 = min(wa(1), wb(1));  t1 = max(wa(2), wb(2));
    t  = linspace(t0, t1, 200001);
    ea = envelope(t - wa(1), wa(2) - wa(1), ramp_dur, ramp_shape);
    eb = envelope(t - wb(1), wb(2) - wb(1), ramp_dur, ramp_shape);
    pw.T   = t1 - t0;
    pw.Ea  = trapz(t, ea .^ 2);
    pw.Eb  = trapz(t, eb .^ 2);
    pw.Eab = trapz(t, ea .* eb);
    t_both = max(0, min(wa(2), wb(2)) - max(wa(1), wb(1)));
    pw.cross_eta = pw.Eab / max(t_both, eps);
    if ramp_dur == 0
        % rectangular pulses: exact values (no quadrature error at the edges)
        pw.Ea = wa(2) - wa(1);  pw.Eb = wb(2) - wb(1);  pw.Eab = t_both;  pw.cross_eta = 1;
    end
end

function e = envelope(t, pd, ramp_dur, shape)
% Amplitude envelope of one pulse starting at t = 0 (the shapes of THERMAL_PARAMETERS)
    in = t >= 0 & t <= pd;
    e  = double(in);
    if ramp_dur > 0
        u = max(0, min(1, min(t, pd - t) ./ ramp_dur));
        if strcmp(shape, 'tukey')
            u = (1 - cos(pi * u)) / 2;
        end
        e = in .* u;
    end
end

% -------------------------------------------------------------------------
function t_on = pulse_onset(windows, t)
% Start of the pulse (row of windows = [start end]) that contains each t
    idx = discretize(t, [windows(:, 1); Inf]);
    t_on = windows(idx, 1);
end

function th = wrap(th)
% Phase in (-pi, pi]; exact multiples of 2*pi become 0
    th = mod(th + pi, 2 * pi) - pi;
    th(abs(th + pi) < 1e-12) = pi;
end
