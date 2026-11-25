function [sensor_data] = acoustic_simulation_elastic(kgrid, medium, source, sensor, input_args, parameters)
% ACOUSTIC_SIMULATION_ELASTIC  Run a k-Wave elastic (shear-wave) simulation via pstdElastic2D/3D
%
% Backend for acoustic_backend: 'kwave_elastic'. Models the skull as a
% solid supporting compressional and shear waves (Gao et al., 2026, IEEE
% TBME 73(3):1298), instead of the fluid skull of kspaceFirstOrder*.
%
% The PRESTUS fluid inputs are translated as follows:
%   medium  - if it does not already carry elastic fields, it is converted
%             by MEDIUM_ELASTIC_PROPERTIES without a skull mask (cS = 0;
%             e.g. the free-water baseline). Only the fields accepted by
%             pstdElastic are passed on.
%   source  - the pressure source (p_mask, p) becomes an equivalent normal
%             stress source: s_mask = p_mask, sxx = syy (= szz) = -p.
%             k-Wave scales both by 2*dt*c0/dx and pstdElastic records
%             p = -(sxx + syy + szz)/3, so the injected pressure matches the
%             fluid solver in a fluid region.
%             A velocity source with a zero Dirichlet pressure mask (internal
%             air, AIR_PRESSURE_OFF_SOURCE) passes the velocity source on
%             and holds every stress component in the mask at zero.
%   sensor  - unchanged (p_max_all, p_min_all, p_final, p are all supported).
%
% Only the MATLAB solvers exist for elastic waves: cpp_* code types fall
% back to their matlab_* equivalent. Axisymmetric grids are not supported.
% pstdElastic is a PSTD scheme without k-space correction; keep
% grid.source_cfl <= 0.3 (Gao et al. used 0.3; the PRESTUS default 0.15 is fine).
%
% Use as:
%   sensor_data = acoustic_simulation_elastic(kgrid, medium, source, sensor, input_args, parameters)
%
% Input:
%   kgrid      - kWaveGrid
%   medium     - elastic medium (from MEDIUM_ELASTIC_PROPERTIES) or fluid medium
%   source     - k-Wave pressure source (p_mask, p[, p_mode])
%   sensor     - k-Wave sensor (mask, record, record_start_index)
%   input_args - struct of k-Wave options (PMLInside, PMLSize, PlotSim, ...)
%   parameters - PRESTUS config (simulation.code_type, simulation.precision, grid)
%
% Output:
%   sensor_data - k-Wave sensor output (p_max_all, p_final, ...) [Pa]
%
% See also: ACOUSTIC_SIMULATION, MEDIUM_ELASTIC_PROPERTIES, PSTDELASTIC3D, PSTDELASTIC2D

arguments
    kgrid      (1,1)
    medium     (1,1) struct
    source     (1,1) struct
    sensor     (1,1) struct
    input_args (1,1) struct
    parameters (1,1) struct
end

    if isfield(parameters.grid, 'axisymmetric') && parameters.grid.axisymmetric == 1
        error('acoustic_simulation_elastic:axisymmetric', ...
            'The kwave_elastic backend does not support axisymmetric grids (set grid.axisymmetric: 0).');
    end

    %% Medium
    if ~isfield(medium, 'sound_speed_shear')
        medium = medium_elastic_properties(parameters, medium, []);
    end
    keep = {'sound_speed_compression', 'sound_speed_shear', 'density', ...
            'alpha_coeff_compression', 'alpha_coeff_shear'};
    medium = rmfield(medium, setdiff(fieldnames(medium), keep));

    %% Source
    if isfield(source, 'u_mask')
        % Velocity source (AIR_PRESSURE_OFF_SOURCE): passed on as it is; a
        % Dirichlet pressure mask (air held at p = 0) becomes zero stress, all
        % components, i.e. a traction-free region
        elastic_source = struct('u_mask', source.u_mask);
        copy = intersect({'ux', 'uy', 'uz', 'u_mode'}, fieldnames(source));   % a column: index it
        for k = 1:numel(copy)
            elastic_source.(copy{k}) = source.(copy{k});
        end
        if isfield(elastic_source, 'u_mode') && startsWith(char(elastic_source.u_mode), 'additive')
            elastic_source.u_mode = 'additive';
        end
        if isfield(source, 'p_mask') && any(source.p_mask(:))
            if ~isfield(source, 'p_mode') || ~strcmp(char(source.p_mode), 'dirichlet')
                error('acoustic_simulation_elastic:source', ...
                    'With a velocity source, a pressure mask must be a zero Dirichlet mask (air).');
            end
            z = zeros(1, size(source.p, 2));
            elastic_source.s_mask = source.p_mask;
            comps = {'sxx', 'syy', 'sxy'};
            if kgrid.dim == 3, comps = {'sxx', 'syy', 'szz', 'sxy', 'sxz', 'syz'}; end
            for c = comps, elastic_source.(c{1}) = z; end
            elastic_source.s_mode = 'dirichlet';
        end
        clear source
    else
    %% Source: pressure -> normal stress
    if ~isfield(source, 'p_mask') || ~isfield(source, 'p')
        error('acoustic_simulation_elastic:source', ...
            'Expected a pressure source (source.p_mask, source.p).');
    end
    neg_p = source.p .* -1;   % CWSourceMatrix supports scalar times, not uminus
    elastic_source = struct('s_mask', source.p_mask, 'sxx', neg_p, 'syy', neg_p);
    if kgrid.dim == 3
        elastic_source.szz = neg_p;
    end
    if isfield(source, 'p_mode')
        mode = char(source.p_mode);
        % 'additive-no-correction' has no elastic equivalent
        if startsWith(mode, 'additive'), mode = 'additive'; end
        elastic_source.s_mode = mode;
    end
    clear neg_p source
    end

    %% Solver options
    % C++/CUDA binaries do not implement the elastic equations.
    code_type = char(parameters.simulation.code_type);
    switch code_type
        case 'cpp_gpu'
            warning('acoustic_simulation_elastic:noCpp', ...
                'No C++/CUDA elastic solver in k-Wave; running pstdElastic with matlab_gpu instead.');
            code_type = 'matlab_gpu';
        case 'cpp_mlx'
            warning('acoustic_simulation_elastic:noCpp', ...
                'No MLX elastic solver in k-Wave; running pstdElastic with matlab_cpu instead.');
            code_type = 'matlab_cpu';
        case 'cpp_cpu'
            warning('acoustic_simulation_elastic:noCpp', ...
                'No C++ elastic solver in k-Wave; running pstdElastic with matlab_cpu instead.');
            code_type = 'matlab_cpu';
    end
    precision = char(parameters.simulation.precision);
    switch code_type
        case 'matlab_gpu', input_args.DataCast = ['gpuArray-', precision];
        case 'matlab_cpu', input_args.DataCast = precision;
        otherwise
            error('Unsupported code_type: %s. Supported options: matlab_cpu, matlab_gpu, cpp_cpu, cpp_gpu, cpp_mlx', code_type);
    end
    % Options of the fluid solvers that pstdElastic does not accept
    input_args = rmfield(input_args, intersect(fieldnames(input_args), ...
        {'SaveToDisk', 'DataName', 'DataPath', 'DeleteData', 'FunctionName', ...
         'DeviceNum', 'NumThreads', 'Axisymmetric'}));
    input_args_cell = zip_fields(input_args);

    fprintf('[acoustic_simulation_elastic] pstdElastic%dD  (%s, %s)\n', kgrid.dim, code_type, precision);
    switch kgrid.dim
        case 3
            sensor_data = pstdElastic3D(kgrid, medium, elastic_source, sensor, input_args_cell{:});
        case 2
            sensor_data = pstdElastic2D(kgrid, medium, elastic_source, sensor, input_args_cell{:});
        otherwise
            error('acoustic_simulation_elastic:dim', 'Elastic simulations require a 2D or 3D grid.');
    end
end
