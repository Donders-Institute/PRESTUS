function sensor_data = fit_complex_recording(sensor_data, dt, p_complex_freqs, p_window)
% FIT_COMPLEX_RECORDING  Complex pressure amplitude from k-Wave's recorded window
%
% With io.save_p_complex, ACOUSTIC_SIMULATION records the pressure over a short
% steady-state window. This replaces the time series (sensor_data.p) by its
% complex amplitude per frequency (STEADY_STATE_COMPLEX_AMPLITUDE). With the
% quarter-period window (p_window.p_max_from_fit), p_max_all / p_min_all,
% bounded by the same window, become +/- the fitted amplitude, in their own
% numeric type and on the same device (gpuArray stays gpuArray).
%
% Use as:
%   sensor_data = fit_complex_recording(sensor_data, dt, p_complex_freqs, p_window)
%
% Input:
%   sensor_data     - k-Wave sensor data; .p [n_points x n_t] when recorded
%   dt              - time step [s] (kgrid.dt)
%   p_complex_freqs - frequencies to fit [Hz]; empty: sensor_data is returned as is
%   p_window        - recording window: record_start_index, p_max_from_fit,
%                     n_samples, points_per_period
%
% Output:
%   sensor_data - with p_complex_fit [n_points x n_freq] and p_complex_window,
%                 without p
%
% See also: ACOUSTIC_SIMULATION, STEADY_STATE_COMPLEX_AMPLITUDE, CHECK_P_COMPLEX_RECORDING

arguments
    sensor_data
    dt (1,1) double {mustBePositive}
    p_complex_freqs double
    p_window
end

    if isempty(p_complex_freqs) || ~isstruct(sensor_data) || ~isfield(sensor_data, 'p')
        return
    end
    sensor_data.p_complex_fit = steady_state_complex_amplitude(sensor_data.p, dt, ...
        p_complex_freqs, p_window.record_start_index);
    sensor_data = rmfield(sensor_data, 'p');
    if p_window.p_max_from_fit
        amp = abs(sensor_data.p_complex_fit(:, 1));
        for f = {'p_max_all', 'p_min_all'}
            if ~isfield(sensor_data, f{1}); continue; end
            if numel(sensor_data.(f{1})) ~= numel(amp)
                error('PRESTUS:pComplexMask', ...
                    '%s has %d values but the sensor recorded %d points: the complex field needs a whole-grid sensor mask.', ...
                    f{1}, numel(sensor_data.(f{1})), numel(amp));
            end
            sgn = 1 - 2 * strcmp(f{1}, 'p_min_all');
            % 'like' keeps both the numeric type and gpuArray-ness (class() of a gpuArray is
            % 'gpuArray', which cast cannot take as a type name).
            sensor_data.(f{1}) = cast(sgn * reshape(amp, size(sensor_data.(f{1}))), 'like', sensor_data.(f{1}));
        end
        fprintf(['[acoustic_simulation] p_complex: fitted over the last quarter period (%d samples, %.1f per period); ' ...
                 'p_max_all / p_min_all are +/- the fitted amplitude.\n'], p_window.n_samples, p_window.points_per_period);
    end
    sensor_data.p_complex_window = p_window;
end
