function [kgrid_b, source_b, sensor_b, info] = water_baseline_time_axis(parameters, kgrid_b, source_b, sensor_b, c_water)
% WATER_BASELINE_TIME_AXIS  Time axis of the free-water baseline sized to its own grid
%
% With grid.water_baseline_time 'beam' (default), the k-Wave free-water baseline
% (WATER_BASELINE) runs only as long as its own grid needs: the start ramp,
% grid.steady_state_transits transits of the grid diagonal at the water sound
% speed, and the steady-state recording window,
%
%     t_end = ramp + transits * diagonal / c_water + window,
%
% capped at the head run's time axis. In homogeneous water with an absorbing
% PML, every source point's wave has reached every grid point after one
% diagonal transit, so the recorded window is in steady state. The head run
% sizes its time axis from its own, larger grid at the slowest tissue sound
% speed (SOURCE_SENSOR_SETUP); the beam box (WATER_BASELINE_BOX) is smaller,
% so its run can be shorter on the same time step. The source signals are the
% head run's, cut to the first Nt steps (CWSourceMatrix.with_nt for lazy
% sources); the recording window keeps its length.
%
% 'full' keeps the head run's time axis. The time axis is also kept
% when grid.sim_time_us fixes the duration, for axisymmetric grids, and when
% the sensor has no recording window.
%
% Use as:
%   [kgrid_b, source_b, sensor_b, info] = water_baseline_time_axis(parameters, kgrid_b, source_b, sensor_b, c_water)
%
% Input:
%   parameters - PRESTUS config: grid.water_baseline_time, grid.steady_state_transits,
%                grid.sim_time_us, grid.axisymmetric, transducer(:).freq_hz
%   kgrid_b    - kWaveGrid of the baseline (the beam box, or the head grid itself)
%   source_b   - k-Wave source on kgrid_b, signals on the head run's time axis
%   sensor_b   - k-Wave sensor with record_start_index on the head run's time axis
%   c_water    - water sound speed [m/s]
%
% Output:
%   kgrid_b    - a new kWaveGrid with the shorter time axis (the input grid is
%                not changed: kWaveGrid is a handle and may be the head run's)
%   source_b   - signals cut to the first Nt steps
%   sensor_b   - record_start_index moved so the window keeps its length
%   info       - struct: mode, nt_head, nt, t_end_us, reason
%
% See also: WATER_BASELINE, WATER_BASELINE_BOX, CWSOURCEMATRIX, SOURCE_SENSOR_SETUP

arguments
    parameters (1,1) struct
    kgrid_b
    source_b   (1,1) struct
    sensor_b
    c_water    (1,1) double {mustBePositive}
end

    mode = 'beam';
    if isfield(parameters.grid, 'water_baseline_time') && ~isempty(parameters.grid.water_baseline_time)
        mode = lower(char(parameters.grid.water_baseline_time));
    end
    if ~any(strcmp(mode, {'beam', 'full'}))
        error('PRESTUS:waterBaselineTime:mode', ...
            'grid.water_baseline_time must be ''beam'' or ''full''; got ''%s''.', mode);
    end
    nt_head = double(kgrid_b.Nt);
    info = struct('mode', mode, 'nt_head', nt_head, 'nt', nt_head, ...
        't_end_us', nt_head * kgrid_b.dt * 1e6, 'reason', '');

    if strcmp(mode, 'full')
        info.reason = 'grid.water_baseline_time is full';
        return
    end
    if isfield(parameters.grid, 'sim_time_us') && ~isempty(parameters.grid.sim_time_us)
        info.reason = 'grid.sim_time_us fixes the duration';
    elseif isfield(parameters.grid, 'axisymmetric') && isequal(parameters.grid.axisymmetric, 1)
        info.reason = 'axisymmetric grid';
    elseif ~isstruct(sensor_b) || ~isfield(sensor_b, 'record_start_index') || isempty(sensor_b.record_start_index)
        info.reason = 'the sensor has no recording window';
    end
    if ~isempty(info.reason)
        fprintf('[water_baseline] time axis of the head run kept (%s)\n', info.reason);
        return
    end

    % Duration the baseline grid needs
    dt = kgrid_b.dt;
    nd = kgrid_b.dim;
    n_vox = [kgrid_b.Nx, kgrid_b.Ny, kgrid_b.Nz];
    spacing = [kgrid_b.dx, kgrid_b.dy, kgrid_b.dz];
    diagonal = norm(n_vox(1:nd) .* spacing(1:nd));                % [m]
    transits = 1;
    if isfield(parameters.grid, 'steady_state_transits') && ~isempty(parameters.grid.steady_state_transits)
        transits = parameters.grid.steady_state_transits;
    end
    f_min = min([parameters.transducer.freq_hz]);
    ramp_s = cw_ramp_periods(kgrid_b.t_array, f_min) / f_min;      % the head source's start ramp
    window_steps = nt_head - double(sensor_b.record_start_index) + 1;
    t_end = ramp_s + transits * diagonal / c_water + window_steps * dt;
    nt = min(nt_head, ceil(t_end / dt));
    info.nt = nt;
    info.t_end_us = nt * dt * 1e6;
    if nt >= nt_head
        info.reason = 'the head run is not longer';
        fprintf('[water_baseline] time axis of the head run kept (%s)\n', info.reason);
        return
    end

    % New grid object with the shorter time axis (same size and time step)
    if nd == 3
        kgrid_new = kWaveGrid(kgrid_b.Nx, kgrid_b.dx, kgrid_b.Ny, kgrid_b.dy, kgrid_b.Nz, kgrid_b.dz);
    else
        kgrid_new = kWaveGrid(kgrid_b.Nx, kgrid_b.dx, kgrid_b.Ny, kgrid_b.dy);
    end
    kgrid_new.setTime(nt, dt);
    kgrid_b = kgrid_new;

    % Signals on the first nt steps (k-Wave rejects signals longer than Nt)
    for field = {'p', 'ux', 'uy', 'uz'}
        f = field{1};
        if ~isfield(source_b, f) || size(source_b.(f), 2) <= nt
            continue
        end
        if isa(source_b.(f), 'CWSourceMatrix')
            source_b.(f) = with_nt(source_b.(f), nt);
        else
            source_b.(f) = source_b.(f)(:, 1:nt);
        end
    end
    sensor_b.record_start_index = nt - window_steps + 1;

    fprintf(['[water_baseline] time axis %d of %d steps (%.1f of %.1f us): ramp %.1f us + %g x %.1f mm ' ...
             'diagonal at %g m/s + %d-step window\n'], nt, nt_head, nt * dt * 1e6, nt_head * dt * 1e6, ...
             ramp_s * 1e6, transits, diagonal * 1e3, c_water, window_steps);
end
