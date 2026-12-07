function params_thermal = thermal_parameters(parameters, silent)
% THERMAL_PARAMETERS  Compute time-stepping parameters for a multi-level thermal sonication protocol
%
% Discretizes a hierarchical pulse protocol into integer time steps at two
% temporal resolutions: fine steps (pt_timestep) covering each pulse ON
% and OFF interval within a pulse train (PT), and coarse steps
% (post_pt_timestep) covering the inter-train OFF periods (PTRI-OFF) and
% the optional post-PTRD steady-state cool-off. The pulses per train
% (PTD/PRI) and trains per PTRD (PTRD/PTRI) define the protocol and must be
% whole numbers (error if not). A period that is not a whole number of time
% steps gets the nearest count, each step stretched to fill it, as
% THERMAL_SCHEDULE steps the simulation; a note is printed. The hierarchy is:
%   pulse (pd / pri) -> pulse train (ptd) -> PTRI reps (ptrd) -> post-PTRD
%
% Use as:
%   params_thermal = thermal_parameters(parameters)
%   params_thermal = thermal_parameters(parameters, silent)
%
% Input:
%   parameters - PRESTUS config; must contain timing sub-struct:
%                timing.pd [s], timing.pri [s], timing.ptd [s],
%                timing.pt_timestep [s], timing.ptri [s], timing.ptrd [s],
%                timing.post_pt_timestep [s], timing.post_ptri_dur [s],
%                timing.equal_step_duration; optional pulse ramp:
%                timing.pulse_ramp_dur [s] per edge, inside PD (default 0),
%                timing.pulse_ramp_shape ('tukey' (default) | 'linear')
%   silent    - suppress console summary printout (optional, default: false)
%
% Output:
%   params_thermal - struct with fields:
%                    pri, pd, ptd, pt_dt [s], dc (duty cycle), prf [Hz],
%                    pt_on_steps_n, pt_on_steps_dur [s],
%                    pt_off_steps_n, pt_off_steps_dur [s],
%                    n_pulses_per_pt, ptri_off [s], ptri_off_steps_n,
%                    n_ptri_reps, post_ptri_steps_n, post_ptri_step_dur [s],
%                    ramp_shape, ramp_dur [s], ramp_env (handle, t in [0,pd]),
%                    ramp_eta (integral(env^2)/pd; 1 without a ramp),
%                    dc_eff (dc*ramp_eta)
%
% See also: THERMAL_SIMULATION, THERMAL_PLOT_PROTOCOL

arguments
    parameters (1,1) struct
    silent     (1,1) logical = false
end

if ~silent
    disp('Implementing thermal protocol...');
end

timing  = parameters.timing;

% === Pulse / Pulse Train (fine timestep: pt_timestep) ===

pri = timing.pri;
pd  = timing.pd;
ptd = timing.ptd;
pt_dt = timing.pt_timestep;

if ~(pd > 0)
    error('PRESTUS:thermal:timing', 'timing.pd must be > 0 for thermal simulations (got %g s).', pd);
end
if pd > pri*(1+1e-9)
    error('PRESTUS:thermal:timing', 'timing.pd (%g s) must not exceed timing.pri (%g s).', pd, pri);
end
if timing.ptri > 0 && ptd > timing.ptri*(1+1e-9)
    error('PRESTUS:thermal:timing', 'timing.ptd (%g s) must not exceed timing.ptri (%g s).', ptd, timing.ptri);
end

dc = pd / pri;  % Duty cycle (computed)

% encode the above in params_thermal
params_thermal.pri = pri;
params_thermal.pd = pd;
params_thermal.ptd = ptd;
params_thermal.pt_dt = pt_dt;
params_thermal.dc = dc;

if timing.equal_step_duration == 0
    % Different durations, fixed steps=1
    params_thermal.pt_on_steps_n   = 1;
    params_thermal.pt_on_steps_dur = pd;
    params_thermal.pt_off_steps_n  = 1;
    params_thermal.pt_off_steps_dur= pri - pd;
else
    % Equal duration, variable steps: the nearest whole number of steps,
    % each stretched to fill the period (as THERMAL_SCHEDULE steps it)
    [params_thermal.pt_on_steps_n,  params_thermal.pt_on_steps_dur]  = fit_steps(pd,       pt_dt, 'Pulse ON (PD)',       'timing.pt_timestep', silent);
    [params_thermal.pt_off_steps_n, params_thermal.pt_off_steps_dur] = fit_steps(pri - pd, pt_dt, 'Pulse OFF (PRI - PD)', 'timing.pt_timestep', silent);
end

% === Pulse envelope ramp (inside PD) ===
% The heat source scales with pressure^2, i.e. with envelope^2. A ramp scales
% the heat of every pulse by ramp_eta = integral(env^2)/pd, so the energy per
% pulse is exact; THERMAL_SIMULATION applies it to Q. Thermal time constants
% (seconds) are far longer than a ramp (milliseconds), so the temperature
% course within a pulse is not resolved.

ramp_dur   = 0;
ramp_shape = 'tukey';                       % default shape when timing.pulse_ramp_shape is not set
if isfield(timing, 'pulse_ramp_dur') && ~isempty(timing.pulse_ramp_dur), ramp_dur = timing.pulse_ramp_dur; end
if isfield(timing, 'pulse_ramp_shape') && ~isempty(timing.pulse_ramp_shape), ramp_shape = lower(char(timing.pulse_ramp_shape)); end

if ~isscalar(ramp_dur) || ~isnumeric(ramp_dur) || ramp_dur < 0
    error('PRESTUS:thermal:ramp', 'timing.pulse_ramp_dur must be a non-negative scalar [s].');
end
if 2*ramp_dur > pd*(1+1e-9)
    error('PRESTUS:thermal:ramp', 'timing.pulse_ramp_dur (%g s) must satisfy 2*pulse_ramp_dur <= pd (%g s).', ramp_dur, pd);
end

params_thermal.ramp_shape = ramp_shape;
params_thermal.ramp_dur   = ramp_dur;
if ramp_dur == 0
    params_thermal.ramp_env = @(t) ones(size(t));
    params_thermal.ramp_eta = 1;
else
    env_edge = ramp_edge(ramp_shape);
    params_thermal.ramp_env = @(t) env_edge(max(0, min(1, min(t, pd - t) ./ ramp_dur)));
    % the same factor that scales Ipa (ACOUSTIC_ANALYSIS)
    params_thermal.ramp_eta = compute_ramp_factor(pd, ramp_dur, ramp_shape);
end
params_thermal.dc_eff = dc * params_thermal.ramp_eta;

% Pulses per PT: part of the protocol itself, so a non-integer count is an error
params_thermal.n_pulses_per_pt = whole_count(ptd, pri, 'timing.ptd', 'timing.pri', 'pulses per pulse train');

% === PTRI repetition ===

params_thermal.ptrd        = timing.ptrd;
params_thermal.ptri        = timing.ptri;
params_thermal.ptri_off    = timing.ptri - ptd;

params_thermal.n_ptri_reps = whole_count(timing.ptrd, timing.ptri, 'timing.ptrd', 'timing.ptri', 'pulse trains');

% === PTRI-off & post-PTRI (coarse timestep: post_pt_timestep) ===

params_thermal.post_pt_timestep = timing.post_pt_timestep;
post_dt = timing.post_pt_timestep;

% PTRI-OFF (between PTs)
if params_thermal.ptri_off <= 0
    params_thermal.ptri_off_steps_n  = 0;
    params_thermal.ptri_off_step_dur = 0;
else
    [params_thermal.ptri_off_steps_n, params_thermal.ptri_off_step_dur] = ...
        fit_steps(params_thermal.ptri_off, post_dt, 'Gap between trains (PTRI - PTD)', 'timing.post_pt_timestep', silent);
end

% Post PTRD steady-state
post_dur = timing.post_ptri_dur;
params_thermal.post_ptri_dur = post_dur;
if post_dur <= 0
    params_thermal.post_ptri_steps_n  = 0;
    params_thermal.post_ptri_step_dur = 0;
else
    [params_thermal.post_ptri_steps_n, params_thermal.post_ptri_step_dur] = ...
        fit_steps(post_dur, post_dt, 'Post-PTRD period', 'timing.post_pt_timestep', silent);
end

% Store derived scalars for convenience (optional)
params_thermal.dc  = dc;
params_thermal.prf = 1 / pri;

%% Protocol Summary

if ~silent
    fprintf('\n========================================\n');
    fprintf('THERMAL PROTOCOL \n');
    fprintf('========================================\n');
    fprintf('Pulse:        PD=%.3fs, PRI=%.3fs (DC=%.1f%%, PRF=%.1fHz)\n', ...
        params_thermal.pd, params_thermal.pri, params_thermal.dc*100, params_thermal.prf);
    
    fprintf('Pulse Train:  PTD=%.2fs = %d pulses (%d ON steps @ %.3g s + %d OFF steps @ %.3g s)\n', ...
        params_thermal.ptd, params_thermal.n_pulses_per_pt, ...
        params_thermal.pt_on_steps_n, params_thermal.pt_on_steps_dur, ...
        params_thermal.pt_off_steps_n, params_thermal.pt_off_steps_dur);
    
    if params_thermal.ramp_dur > 0
        fprintf('Ramp:         %s, %.3gs per edge (energy factor %.3f, effective DC=%.1f%%)\n', ...
            params_thermal.ramp_shape, params_thermal.ramp_dur, params_thermal.ramp_eta, params_thermal.dc_eff*100);
    end

    fprintf('PTRI:         PTRI=%.1fs (%d reps/PTD, PTRI-OFF=%.1fs = %d coarse steps @ %.2fs)\n', ...
        params_thermal.ptri, params_thermal.n_ptri_reps, params_thermal.ptri_off, ...
        params_thermal.ptri_off_steps_n, params_thermal.ptri_off_step_dur);
    
    fprintf('PTRD:         PTRD=%.1fs total sonication\n', params_thermal.ptrd);
    
    if params_thermal.post_ptri_steps_n > 0
        fprintf('Steady-state:     %.0fs post-PTRD (%d steps @ %.1fs)\n', ...
            params_thermal.post_ptri_dur, params_thermal.post_ptri_steps_n, params_thermal.post_ptri_step_dur);
    else
        fprintf('Steady-state:     None requested\n');
    end
    
    total_fine_steps = params_thermal.n_pulses_per_pt * ...
        (params_thermal.pt_on_steps_n + params_thermal.pt_off_steps_n) * params_thermal.n_ptri_reps;
    total_coarse_steps = params_thermal.ptri_off_steps_n * params_thermal.n_ptri_reps + params_thermal.post_ptri_steps_n;
    
    fprintf('Simulation steps:  %d fine + %d coarse = %d total\n', total_fine_steps, total_coarse_steps, total_fine_steps + total_coarse_steps);
    fprintf('========================================\n\n');
end
end

function [n, step_dur] = fit_steps(dur, dt, label, key, silent)
% Whole number of steps covering a period of length dur at about dt each: the
% nearest count (at least 1), each step stretched to dur/n so the period keeps
% its exact length. THERMAL_SCHEDULE steps the simulation the same way.
if ~(dt > 0)
    error('PRESTUS:thermal:timing', '%s must be > 0 (got %g s).', key, dt);
end
if dur <= 1e-12
    n = 0;
    step_dur = 0;
    return
end
n = max(1, round(dur / dt));
step_dur = dur / n;
if ~silent && abs(step_dur - dt) > 1e-6 * dt
    fprintf('[thermal_parameters] %s of %g s is not a whole number of %s steps (%g s): using %d steps of %g s.\n', ...
        label, dur, key, dt, n, step_dur);
end
end

function n = whole_count(total, interval, total_key, interval_key, what)
% Number of intervals in a protocol duration; it must be whole, since it
% defines the protocol (how many pulses or trains are delivered).
if ~(interval > 0)
    error('PRESTUS:thermal:timing', '%s must be > 0 for thermal simulations (got %g s).', interval_key, interval);
end
ratio = total / interval;
n = round(ratio);
if abs(ratio - n) > 1e-6
    lo = floor(ratio);
    if lo >= 1
        hint = sprintf('%g or %g s', lo * interval, (lo + 1) * interval);
    else
        hint = sprintf('%g s', interval);
    end
    error('PRESTUS:thermal:timing', ...
        '%s / %s = %g / %g = %g %s; the protocol needs a whole number. Set %s to a multiple of %s (nearest: %s).', ...
        total_key, interval_key, total, interval, ratio, what, total_key, interval_key, hint);
end
end

function f = ramp_edge(shape)
% Rising edge of the ramp envelope (amplitude) on u in [0,1], f(0)=0, f(1)=1;
% the shapes of COMPUTE_RAMP_FACTOR.
switch shape
    case 'linear'
        f = @(u) u;
    case 'tukey'
        f = @(u) (1 - cos(pi*u)) / 2;
    otherwise
        error('PRESTUS:thermal:ramp', 'Unknown timing.pulse_ramp_shape ''%s'' (use linear or tukey).', shape);
end
end
