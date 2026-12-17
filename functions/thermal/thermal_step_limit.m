function sched = thermal_step_limit(sched, dt_max)
% THERMAL_STEP_LIMIT  Split the pulse-train segments of a thermal schedule into diffusion steps
%
% The pulse_resolved branch is the step rule from the pulse-model benchmark
% (PRESTUS_dev figures/thermal_pulse_model; default since 14 Dec 2026).
% One step per long pulse or gap underestimated the brain peak by 6.5 to 14 %
% at PD 3 to 6 s (0.5 mm grid; partly from recording only at pulse and gap
% ends, fixed since); 0.1 s steps stayed within 0.13 % of 20 ms steps at PD
% 0.3 to 6 s.
%
% Segments inside pulse trains (sched.fine) are stepped as follows:
%   'train_averaged' - ceil(dur / dt_max) steps, as before.
%   'pulse_resolved' - at least ceil(dur / dt_max) steps. A finer schedule
%                      from timing.pt_timestep (equal_step_duration 1) is
%                      kept; one step per pulse and per gap
%                      (equal_step_duration 0) is split when the pulse or gap
%                      is longer than dt_max.
% Segments between pulse trains and after the last one keep their steps
% (post_pt_timestep).
%
% Use as:
%   sched = thermal_step_limit(sched, dt_max)
%
% Input:
%   sched  - schedule from THERMAL_SCHEDULE (fields dur, n_steps, fine, pulse_model)
%   dt_max - diffusion step limit [s]: 0.1 * dx^2 / max diffusivity (THERMAL_SIMULATION)
%
% Output:
%   sched  - with n_steps, step_dur, and total_steps updated
%
% See also: THERMAL_SCHEDULE, THERMAL_SIMULATION

if ~(isscalar(dt_max) && isfinite(dt_max) && dt_max > 0)
    error('thermal_step_limit:dtMax', 'dt_max must be a positive finite scalar [s].');
end
in_train = sched.fine;
need = max(1, ceil(sched.dur(in_train) / dt_max - 1e-9));   % tolerance: dur an exact multiple of dt_max
if strcmp(sched.pulse_model, 'train_averaged')
    sched.n_steps(in_train) = need;
else
    sched.n_steps(in_train) = max(sched.n_steps(in_train), need);
end
sched.step_dur    = sched.dur ./ sched.n_steps;
sched.total_steps = sum(sched.n_steps);
end
