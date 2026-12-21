function [kgrid, source, sensor, source_labels, src_weights] = source_sensor_setup(parameters, max_sound_speed, trans_pos_final, focus_pos_final, grid_time_step, min_sound_speed, options)
% SOURCE_SENSOR_SETUP  Create kWaveGrid, CW source, and full-grid sensor for a TUS simulation
%
% Builds the k-Wave computational grid (kWaveGrid) in 2-D or 3-D from
% parameters.grid.dims and resolution_mm.
%
% --- Time axis ---
%
% dt  is derived from two quantities:
%   PPW  = max_sound_speed / (freq_hz * dx)   [spatial samples per wavelength]
%   CFL  = grid.source_cfl  (default 0.15; 0.10 for jwave time-domain solvers)
%   PPP  = ceil(PPW / CFL)                    [temporal samples per period]
%   dt   = wave_period / PPP                   [time step, s]
% grid.source_ppp, when set, gives PPP directly (PPW and CFL are then unused).
%
% max_sound_speed sets PPW (and therefore dt): using the fastest medium
% gives the smallest dt, which is numerically stable everywhere.
% Override dt by passing a non-empty grid_time_step.
%
% Stability: with the medium given (option StabilityMedium) and
% grid.source_limit_fraction ~= 0, the automatic dt is checked against
% k-Wave's stability limit (checkStability) before the source is built; when
% dt exceeds it, dt = limit * grid.source_limit_fraction. checkStability reads
% only the grid's wavenumbers and the medium, not dt, so the source is built
% once (the pipeline used to build it, then rebuild it at the smaller dt).
%
% A PPW check is run against grid.min_ppw (default 6) using min_sound_speed
% (shortest wavelength, worst-case spatial sampling). A warning is issued
% when the grid is too coarse.
%
% t_end is the simulation duration:
%   t_end = grid_diagonal / min_sound_speed
% or grid.sim_time_us when set (a fixed duration, e.g. to match a reference
% simulation).
%
% min_sound_speed (the slowest medium, typically water at ~1500 m/s) is
% used here — NOT max_sound_speed. Using max_sound_speed would shorten the
% simulation when bone is present (e.g. skull at 2800 m/s cuts t_end by
% ~1.9×), causing the wavefront traveling through slow tissue to not reach
% steady state at and beyond the focal peak, producing an artefactual
% post-peak pressure drop.
%
% The sensor records p_max_all, p_min_all, and p_final over the last
% grid.steady_state_num_periods wave periods (default 3), in steady state.
%
% Use as:
%   [kgrid, source, sensor, source_labels] = ...
%       source_sensor_setup(parameters, max_sound_speed, trans_pos_final, focus_pos_final)
%   [kgrid, source, sensor, source_labels] = ...
%       source_sensor_setup(parameters, max_sound_speed, trans_pos_final, focus_pos_final, grid_time_step)
%   [kgrid, source, sensor, source_labels] = ...
%       source_sensor_setup(parameters, max_sound_speed, trans_pos_final, focus_pos_final, grid_time_step, min_sound_speed)
%   [kgrid, source, sensor, source_labels, src_weights] = source_sensor_setup(...)
%   [...] = source_sensor_setup(..., grid_time_step, min_sound_speed, 'StabilityMedium', kwave_medium)
%
% Input:
%   parameters      - PRESTUS config; must contain grid.dims, grid.resolution_mm [mm],
%                     grid.source_cfl, grid.min_ppw, grid.use_kWaveArray, io.dir_cache,
%                     and transducer(1).freq_hz [Hz]
%   max_sound_speed - maximum sound speed across all media [m/s]
%   trans_pos_final - transducer position in grid indices
%   focus_pos_final - focus position in grid indices
%   grid_time_step  - override dt [s] (optional, default: auto)
%   min_sound_speed - minimum sound speed across all media [m/s] (optional, default: max_sound_speed).
%                     Used for (1) the PPW spatial-sampling check and (2) computing t_end so
%                     the simulation runs long enough for waves in slow media to reach steady state.
%
% Options:
%   StabilityMedium - k-Wave medium struct (sound_speed, density, alpha_coeff,
%                     alpha_power); [] (default): no stability check
%
% parameters.grid.steady_state_transits (optional, default: 1) and
% parameters.grid.steady_state_num_periods (optional, default: 3) set the
% simulated duration (in domain-diagonal transits at the slowest sound speed)
% and the number of trailing periods recorded as steady state. Compact,
% strongly reflective domains (e.g. a skull partial-FOV crop) may need more;
% increase both until Isppa and focal depth stop changing. See
% doc_parameters.md.
%
% Output:
%   kgrid         - kWaveGrid with time axis set
%   source        - struct with source.p_mask and source.p
%   sensor        - struct with sensor.mask, sensor.record, sensor.record_start_index
%   source_labels - grid of integer element labels (0 = inactive)
%   src_weights   - per-element grid weights of the source points (SOURCE_CREATE)
%
% See also: SOURCE_CREATE, GRID_TISSUE_SETUP, GRID_TRANSDUCER_LOCATION

arguments
    parameters      (1,1) struct
    max_sound_speed (1,1) {mustBeNumeric, mustBePositive}
    trans_pos_final (1,:) {mustBeNumeric}
    focus_pos_final (1,:) {mustBeNumeric}
    grid_time_step  {mustBeNumeric} = []
    min_sound_speed {mustBeNumeric} = []
    options.StabilityMedium = []
end

    % Creates a simulation grid in 3 or 2 dimensions
    if numel(parameters.grid.dims) == 3
        kgrid = kWaveGrid(parameters.grid.dims(1), parameters.grid.resolution_mm/1e3, ...
                      parameters.grid.dims(2), parameters.grid.resolution_mm/1e3, ...
                      parameters.grid.dims(3), parameters.grid.resolution_mm/1e3);
    elseif numel(parameters.grid.dims) == 2
        kgrid = kWaveGrid(parameters.grid.dims(1), parameters.grid.resolution_mm/1e3, ...
                      parameters.grid.dims(2), parameters.grid.resolution_mm/1e3);
    end

    % The time step (dt) is constrained by the highest frequency present: a shorter
    % wave period requires finer temporal sampling to satisfy the CFL condition and
    % avoid staircasing the waveform. Using the lowest frequency would under-sample
    % higher-frequency transducers. The PPW check is also run against the highest
    % frequency (shortest wavelength = worst-case spatial sampling).
    freqs_all  = [parameters.transducer.freq_hz];
    freq_hz_max = max(freqs_all);
    tx = parameters.transducer(freqs_all == freq_hz_max);
    tx = tx(1);   % pick first if multiple transducers share the max frequency
    if numel(unique(freqs_all)) > 1
        fprintf(['Multi-frequency setup: grid time step and PPW sized for highest frequency ' ...
                 '%g Hz (transducer frequencies: %s Hz).\n'], freq_hz_max, num2str(freqs_all));
    end
    wave_period = 1 / tx.freq_hz;    % period [s] — based on highest frequency
    
    % Check the number of input arguments
    % As a default the time step is based on the CFL number (grid.source_cfl,
    % default 0.15, or 0.10 for jwave time-domain solvers). If grid_time_step is given (non-empty), the function was
    % called a second time with a smaller time step due to simulation instability.
    dt_override = ~isempty(grid_time_step);
    if ~dt_override
        % Calculate the time step using an integer number of points per period
        % PPW: Spatial samples per wavelength at source freq; ensures dx resolves waves (minimum grid.min_ppw, default 6).
        if ~isfield(parameters.grid, 'source_ppw') || isempty(parameters.grid.source_ppw)
            points_per_wavelength = max_sound_speed /(tx.freq_hz * parameters.grid.resolution_mm/1e3);
        else
            points_per_wavelength = parameters.grid.source_ppw;
        end
        % Courant-Friedrichs-Lewy: Fraction of dx/c for dt; matches config_default.yaml.
        if ~isfield(parameters.grid, 'source_cfl') || isempty(parameters.grid.source_cfl)
            % jwave time-domain solvers (PSTD, FD) use a Stokes (y=2) absorber whose
            % stability margin depends on alpha_coeff.  High-attenuation skull tissue
            % (>~15 dB/cm/MHz) tightens the effective stability limit beyond the pure
            % acoustic CFL bound of 1/(pi*sqrt(ndim)).  A conservative default of 0.10
            % keeps the absorption metric well within the stable regime; users can
            % override with grid.source_cfl if the medium is low-absorption.
            is_jwave_td = isfield(parameters, 'acoustic_backend') && ...
                startsWith(lower(parameters.acoustic_backend), 'jwave') && ...
                (~isfield(parameters, 'jwave') || ~isfield(parameters.jwave, 'solver') || ...
                 ~strcmpi(parameters.jwave.solver, 'helmholtz'));
            if is_jwave_td
                cfl = 0.10;
                fprintf(['[source_sensor_setup] jwave time-domain backend detected: ' ...
                         'using conservative CFL=%.2f (override with grid.source_cfl).\n'], cfl);
            else
                cfl = 0.15;
            end
        else
            cfl = parameters.grid.source_cfl;
        end
        % Temporal samples per wave period (grid.source_ppp sets it directly)
        if isfield(parameters.grid, 'source_ppp') && ~isempty(parameters.grid.source_ppp)
            points_per_period = parameters.grid.source_ppp;
        else
            points_per_period = ceil(points_per_wavelength / cfl);
        end
        % Calculate time step dt  
        grid_time_step = (wave_period / points_per_period);
        % Validate PPW against minimum requirement using the slowest medium
        % speed (shortest wavelength = worst-case spatial sampling).
        % max_sound_speed is intentionally NOT used here — it gives the
        % best-case PPW and would miss under-sampling in slow tissues.
        if isfield(parameters.grid, 'min_ppw') && ~isempty(parameters.grid.min_ppw)
            min_ppw = parameters.grid.min_ppw;
        else
            min_ppw = 6;
        end
        if nargin >= 6 && ~isempty(min_sound_speed)
            c_check = min_sound_speed;
        else
            c_check = max_sound_speed;  % fallback: fastest medium (overestimates PPW)
        end
        ppw_actual = c_check / (tx.freq_hz * parameters.grid.resolution_mm / 1e3);
        if ppw_actual < min_ppw
            dx_required_mm = c_check / (tx.freq_hz * min_ppw) * 1e3;
            msg = sprintf(['PPW %.1f < minimum %.0f at %.0f Hz with %.2f mm resolution ' ...
                     '(based on min. sound speed %.0f m/s). ' ...
                     'Reduce grid.resolution_mm to \x2264 %.2f mm.'], ...
                ppw_actual, min_ppw, tx.freq_hz, parameters.grid.resolution_mm, ...
                c_check, dx_required_mm);
            % jwave's Stokes absorption amplifies aliased high-k modes at PPW < 6,
            % causing divergence (NaN). Treat as hard error for jwave backends.
            is_jwave = isfield(parameters, 'acoustic_backend') && ...
                       startsWith(parameters.acoustic_backend, 'jwave');
            if is_jwave
                error('source_sensor_setup:ppwTooLow', '%s\n%s', msg, ...
                    'jwave PSTD/FD with absorption diverges (NaN) at PPW < min_ppw. Reduce resolution.');
            else
                prev_state = warning('off', 'backtrace');
                warn(msg);
                warn(prev_state);
            end
        end
        % Head and phantom media: a coarse grid staircases the tissue transitions
        % (skull, scalp), which may affect the results (also flagged by the Nexus).
        staircase_mm = 0.75;
        if isfield(parameters, 'simulation') && isfield(parameters.simulation, 'medium') && ...
                any(strcmp(parameters.simulation.medium, {'layered', 'phantom'})) && ...
                parameters.grid.resolution_mm > staircase_mm
            warn('source_sensor_setup:staircasing', ...
                ['Grid resolution %.2f mm > %.2f mm: staircasing at the head tissue transitions ' ...
                 '(skull, scalp) may affect the results. Use %.2f mm or finer for results you report.'], ...
                parameters.grid.resolution_mm, staircase_mm, staircase_mm);
        end
        % Print parameter summary
        if isfield(parameters.grid, 'source_ppp') && ~isempty(parameters.grid.source_ppp)
            fprintf('Calculating the time step of %.1d from grid.source_ppp = %d.\n', ...
                grid_time_step, points_per_period);
        else
            fprintf('Calculating the time step of %.1d based on PPW %.1f, CFL= %.2f and PPP %d.\n', ...
                grid_time_step, points_per_wavelength, cfl, points_per_period);
        end
    else
        fprintf('Using the time step of %.1d based on approx. max. stable time step.\n', ...
            grid_time_step);
    end

    % Stability limit before the source is built (see the header)
    if ~dt_override && ~isempty(options.StabilityMedium) && ...
            isfield(parameters.grid, 'source_limit_fraction') && ...
            ~isempty(parameters.grid.source_limit_fraction) && parameters.grid.source_limit_fraction ~= 0
        disp('Checking CFL stability condition...')
        dt_stability_limit = checkStability(kgrid, options.StabilityMedium);
        fprintf('Stability limit estimate for time step: %.1d.\n', dt_stability_limit);
        if ~isinf(dt_stability_limit) && grid_time_step > dt_stability_limit
            disp('Adapting time step for simulation stability...')
            grid_time_step = dt_stability_limit * parameters.grid.source_limit_fraction;
            fprintf('Using the time step of %.1d based on approx. max. stable time step.\n', ...
                grid_time_step);
        end
    end

    % Calculate the number of time steps to reach steady state.
    % Use min_sound_speed so that the simulation runs long enough for the
    % wave to traverse the full grid through the slowest medium (e.g. water
    % at 1500 m/s).  Using max_sound_speed underestimates t_end when bone is
    % present, cutting the simulation short before the steady-state field
    % develops beyond the focal peak.
    if nargin >= 6 && ~isempty(min_sound_speed)
        t_end_speed = min_sound_speed;
    else
        t_end_speed = max_sound_speed;
    end
    if isfield(parameters.grid, 'steady_state_transits') && ~isempty(parameters.grid.steady_state_transits)
        steady_state_transits = parameters.grid.steady_state_transits;
    else
        steady_state_transits = 1;
    end
    t_end = steady_state_transits * sqrt(kgrid.x_size.^2 + kgrid.z_size.^2 + kgrid.y_size.^2) / t_end_speed;    % [s]
    fixed_t_end = isfield(parameters.grid, 'sim_time_us') && ~isempty(parameters.grid.sim_time_us);
    if fixed_t_end
        t_end = parameters.grid.sim_time_us * 1e-6;
    end

    % jwave steady-state safety margin.
    % jwave's PML sits INSIDE the declared grid (k-Wave's sits outside), so
    % run_jwave_sim.py's auto_pad_for_pml silently EXPANDS the domain actually
    % propagated over whenever the transducer source lands within pml_size
    % voxels of the FOV boundary -- which can still happen even after
    % acoustic_fov_crop.m's PML pre-expansion: a source near the boundary
    % makes run_jwave_sim.py pad the grid by up to pml_size per side, which
    % t_end does not see. Add the worst-case margin (PML on both ends of one
    % axis) so the recording window starts after the wavefront has crossed
    % the simulated domain, whether or not the pad triggers.
    if ~fixed_t_end && isfield(parameters, 'acoustic_backend') && strcmpi(parameters.acoustic_backend, 'jwave')
        if isfield(parameters.grid, 'pml_size') && isnumeric(parameters.grid.pml_size)
            pml_voxels = max(parameters.grid.pml_size(:));
        else
            pml_voxels = 40;   % worst case: resolve_jwave_pml_size.m clips 'auto' to [10, 40]
        end
        pml_margin_s = 2 * pml_voxels * parameters.grid.resolution_mm * 1e-3 / t_end_speed;
        fprintf('[source_sensor_setup] jwave steady-state safety margin: +%.2f periods (t_end +%.2f us) for possible PML auto-padding\n', ...
            pml_margin_s / wave_period, pml_margin_s * 1e6);
        t_end = t_end + pml_margin_s;
    end

    simulation_time_points = round(t_end / grid_time_step);

    % Create the time array
    kgrid.setTime(simulation_time_points, grid_time_step);

    % The steady-state window (last num_periods periods) must fit in the
    % run; checked here so a misfit stops before the source is built
    if isfield(parameters.grid, 'steady_state_num_periods') && ~isempty(parameters.grid.steady_state_num_periods)
        num_periods = parameters.grid.steady_state_num_periods;
    else
        num_periods = 3;
    end
    time_points_to_record = round(num_periods * wave_period / kgrid.dt);
    if simulation_time_points - time_points_to_record + 1 < 1
        if fixed_t_end
            hint = sprintf('Lengthen grid.sim_time_us to at least %.3g us or', ...
                time_points_to_record * kgrid.dt * 1e6);
        else
            hint = 'Increase grid.steady_state_transits or';
        end
        error('source_sensor_setup:recordWindow', ...
            ['The steady-state window (%g periods, %d time steps) is longer than the simulation ' ...
             '(%d time steps, %.3g us). %s lower grid.steady_state_num_periods.'], ...
            num_periods, time_points_to_record, simulation_time_points, ...
            simulation_time_points * kgrid.dt * 1e6, hint);
    end

    % Create source (transducer with focuspoint).
    % Always use output_affix so each simulation variant (default, Temp-H/L,
    % Trans-H/L) computes its own kwave_source.mat with the correct time
    % axis for that variant's medium speed.  preproc_affix is intentionally
    % NOT used here — it only applies to head-preprocessing file lookups in
    % preproc_head.m.
    source_affix = parameters.io.output_affix;
    parameters.io.filename_kwave_source  = fullfile(parameters.io.dir_cache, ...
        sprintf('sub-%03d_%s_kwave_source%s.mat', ...
        parameters.subject_id, parameters.simulation.medium, source_affix));

    % build per-transducer positions for geometry (both kWaveArray and non-kWaveArray paths)
    if numel(parameters.transducer) > 1
        nT = numel(parameters.transducer);
        trans_pos = zeros(nT, numel(parameters.grid.dims));
        focus_pos = zeros(nT, numel(parameters.grid.dims));

        for ti = 1:nT
            tr = parameters.transducer(ti);

            % transducer position in grid
            if isfield(tr, 'trans_pos') && ~isempty(tr.trans_pos)
                pos = tr.trans_pos;
                if size(pos,1) > size(pos,2)
                    pos = pos';
                end
                trans_pos(ti,:) = pos;
            else
                trans_pos(ti,:) = trans_pos_final;
            end

            % focus position in grid
            if isfield(tr, 'focus_pos') && ~isempty(tr.focus_pos)
                fpos = tr.focus_pos;
                if size(fpos,1) > size(fpos,2)
                    fpos = fpos';
                end
                focus_pos(ti,:) = fpos;
            else
                focus_pos(ti,:) = focus_pos_final;
            end
        end
    else
        % single-transducer case
        trans_pos = trans_pos_final;
        focus_pos = focus_pos_final;
    end
    % The source is always built: a saved kwave_source.mat is an output, never
    % read back (it holds the drive sampled at one time step and no element weights)
    [source, source_labels, ~, src_weights] = source_create(parameters, kgrid, trans_pos, focus_pos);
    % Save the source matrix (controlled by io.save_source_matrices,
    % falling back to io.save_matrices, defaulting to true)
    if should_save_output(parameters.io, 'save_source_matrices')
        save(parameters.io.filename_kwave_source, 'source', 'source_labels','-v7.3');
    else
        disp('Not saving kwave source matrix ...')
    end

    % Creates a sensor that records the the maximum and final pressure
    % values in every point of the grid
    sensor = struct();
    sensor.mask = ones(parameters.grid.dims);
    sensor.record = {'p_max_all','p_min_all','p_final'};

    % Record the last num_periods cycles in steady state (when sonic waves
    % have traversed the entire medium); the window is checked after setTime
    sensor.record_start_index = simulation_time_points - time_points_to_record + 1;

    fprintf('[source_sensor_setup] ---- simulation grid summary ----\n');
    fprintf('[source_sensor_setup] Grid dims         : %s\n', num2str(parameters.grid.dims));
    fprintf('[source_sensor_setup] Resolution        : %.4f mm\n', parameters.grid.resolution_mm);
    fprintf('[source_sensor_setup] Frequency         : %.2f kHz\n', tx.freq_hz / 1e3);
    if ~isempty(min_sound_speed)
        ppw_report = min_sound_speed / (tx.freq_hz * parameters.grid.resolution_mm / 1e3);
    else
        ppw_report = max_sound_speed / (tx.freq_hz * parameters.grid.resolution_mm / 1e3);
    end
    fprintf('[source_sensor_setup] PPW (min speed)   : %.2f\n', ppw_report);
    fprintf('[source_sensor_setup] dt                : %.4e s\n', kgrid.dt);
    fprintf('[source_sensor_setup] Nt                : %d\n', simulation_time_points);
    fprintf('[source_sensor_setup] t_end             : %.4f ms\n', simulation_time_points * kgrid.dt * 1e3);
    fprintf('[source_sensor_setup] Record start idx  : %d  (steady-state window: last %g periods)\n', sensor.record_start_index, num_periods);
    if fixed_t_end
        fprintf('[source_sensor_setup] Duration          : fixed (grid.sim_time_us = %g), last %g periods recorded\n', ...
            parameters.grid.sim_time_us, num_periods);
    else
        fprintf('[source_sensor_setup] Duration          : %g domain-diagonal transit(s), last %g periods recorded\n', ...
            steady_state_transits, num_periods);
    end
    fprintf('[source_sensor_setup] ------------------------------------\n');

end
