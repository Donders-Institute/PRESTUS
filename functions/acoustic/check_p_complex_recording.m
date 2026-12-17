function record_gb = check_p_complex_recording(n_points, n_samples, precision, n_freqs)
% CHECK_P_COMPLEX_RECORDING  Stop before k-Wave when the io.save_p_complex recording is too large
%
% io.save_p_complex records the pressure time series at every sensor point:
% the last quarter period for one frequency, the steady-state window for
% several (ACOUSTIC_SIMULATION). The recording is held in memory, on the GPU
% for matlab_gpu, where an array also cannot exceed 2^31 - 1 elements. Both
% limits are checked here, before k-Wave starts, instead of after the time
% loop (about 15 min on a large head grid).
%
% The memory limit is 8 GB; 2^31 elements need 8.6 GB in single and 17 GB in
% double precision, so the 8 GB limit also keeps a gpuArray below its size
% limit. The element count is checked too, so a change of the memory limit
% cannot hide it.
%
% Use as:
%   record_gb = check_p_complex_recording(n_points, n_samples, precision, n_freqs)
%
% Input:
%   n_points  - number of sensor points (nnz(sensor.mask))
%   n_samples - recorded time steps per point
%   precision - 'single' or 'double' (simulation.precision)
%   n_freqs   - number of frequencies of the setup (1 = quarter-period fit)
%
% Output:
%   record_gb - size of the recording [GB]
%
% Errors:
%   PRESTUS:pComplexTooLarge - the recording exceeds 8 GB or 2^31 - 1 elements
%
% See also: ACOUSTIC_SIMULATION, STEADY_STATE_COMPLEX_AMPLITUDE

arguments
    n_points  (1,1) double {mustBeNonnegative}
    n_samples (1,1) double {mustBeNonnegative}
    precision {mustBeMember(precision, {'single', 'double'})}
    n_freqs   (1,1) double {mustBePositive, mustBeInteger}
end

    max_record_gb = 8;
    max_elements  = double(intmax('int32'));    % largest gpuArray
    bytes         = 4 * (1 + strcmp(precision, 'double'));
    n_elements    = n_points * n_samples;
    record_gb     = n_elements * bytes / 1e9;
    if record_gb <= max_record_gb && n_elements <= max_elements
        return
    end
    if n_freqs == 1
        what = sprintf(['The complex pressure field (io.save_p_complex) is fitted to the last quarter period ' ...
                        'of the pressure time series, which is held in memory']);
        fix  = ['Use a partial acoustic FOV (grid.acoustic_fov_diameter_mm, grid.acoustic_fov_length_mm) ' ...
                'or a coarser grid (grid.resolution_mm)'];
    else
        what = sprintf(['The complex pressure fields of a multi-frequency setup (io.save_p_complex) need the ' ...
                        'steady-state window of the pressure time series in memory']);
        fix  = ['Use a partial acoustic FOV (grid.acoustic_fov_diameter_mm, grid.acoustic_fov_length_mm), ' ...
                'a coarser grid or fewer periods (grid.steady_state_num_periods)'];
    end
    error('PRESTUS:pComplexTooLarge', ...
        ['%s: %.1f GB (%d points x %d time steps, %s precision, %.2g values); the limits are %d GB ' ...
         'and %.3g values (largest GPU array). %s.'], ...
        what, record_gb, round(n_points), round(n_samples), precision, n_elements, ...
        max_record_gb, max_elements, fix);
end
