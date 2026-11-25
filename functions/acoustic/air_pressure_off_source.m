function [source, info] = air_pressure_off_source(parameters, source, kgrid, medium, air_mask, offset)
% AIR_PRESSURE_OFF_SOURCE  Model internal air as a pressure-release region in k-Wave
%
% With headmodel.air_cavities.model 'pressure_off' (experimental), the
% pressure in internal air is held at zero, as BabelBrain does with its air
% mask: a k-Wave Dirichlet pressure source on the air voxels with one zero
% signal. k-Wave allows one pressure-source mode, so the transducer becomes a
% normal-velocity source (TRANSDUCER_VELOCITY_SOURCE). The free-water
% baseline calls this with an empty mask, so that ISPPA targeting compares
% the same source model.
%
% A low-density "pseudo-air" medium is no alternative: at 0.5 mm it is
% unstable at CFL 0.3 and, where stable, reflects too little (|R| 0.67 instead
% of 0.99 for 5 kg/m^3; PRESTUS_dev figures/aircav_pseudoair).
%
% Returns the source unchanged when the model is 'none' (default).
%
% Use as:
%   [source, info] = air_pressure_off_source(parameters, source, kgrid, medium, air_mask)
%   [source, info] = air_pressure_off_source(..., offset)
%
% Input:
%   parameters - PRESTUS config (headmodel.air_cavities.model, transducer, grid)
%   source     - k-Wave source with the transducer as p_mask / p
%   kgrid      - kWaveGrid (2D or 3D; not axisymmetric)
%   medium     - k-Wave medium (sound_speed, density)
%   air_mask   - logical mask of internal air on kgrid ([] = none, e.g. free water)
%   offset     - voxel offset of kgrid within the grid of the transducer positions
%                (TRANSDUCER_VELOCITY_SOURCE); default zeros
%
% Output:
%   source - u_mask/ux/uy(/uz) for the transducer; p_mask/p/p_mode 'dirichlet'
%            (one zero row) for the air
%   info   - struct: model, n_air (voxels held at zero), n_overlap (air voxels
%            dropped because the source occupies them)
%
% See also: TRANSDUCER_VELOCITY_SOURCE, AIR_CAVITY_MASK, ACOUSTIC_WRAPPER, WATER_BASELINE

arguments
    parameters (1,1) struct
    source     (1,1) struct
    kgrid
    medium     (1,1) struct
    air_mask   = []
    offset     = []
end

    info = struct('model', air_model(parameters), 'n_air', 0, 'n_overlap', 0);
    if ~strcmp(info.model, 'pressure_off')
        return
    end
    if isfield(parameters.grid, 'axisymmetric') && isequal(parameters.grid.axisymmetric, 1)
        error('air_pressure_off_source:axisymmetric', ...
            ['headmodel.air_cavities.model ''pressure_off'' needs a 2D or 3D Cartesian grid; ' ...
             'axisymmetric grids are not supported.']);
    end
    types = arrayfun(@(t) char(t.type), parameters.transducer, 'UniformOutput', false);
    if ~all(strcmp(types, 'annular'))
        error('air_pressure_off_source:transducerType', ...
            ['headmodel.air_cavities.model ''pressure_off'' supports annular transducers only ' ...
             '(the velocity source needs the bowl normals).']);
    end

    if ~isfield(source, 'u_mask')                       % not converted yet
        source = transducer_velocity_source(source, kgrid, medium, parameters, offset);
    end

    if isempty(air_mask) || ~any(air_mask(:))
        return
    end
    air = logical(air_mask);
    if ~isequal(size(air), size(source.u_mask))
        error('air_pressure_off_source:size', ...
            'Air mask [%s] and simulation grid [%s] differ.', ...
            num2str(size(air)), num2str(size(source.u_mask)));
    end
    overlap = air & source.u_mask;
    info.n_overlap = nnz(overlap);
    if info.n_overlap > 0
        air(overlap) = false;
        warning('air_pressure_off_source:overlap', ...
            '%d air voxels lie on the transducer source and are not held at zero.', info.n_overlap);
    end
    source.p_mask = air;
    source.p      = zeros(1, kgrid.Nt);                 % one signal for every air voxel
    source.p_mode = 'dirichlet';
    info.n_air = nnz(air);
    fprintf(['[air_pressure_off_source] Internal air as pressure release: %d voxels held at p = 0; ' ...
             'transducer as a normal-velocity source.\n'], info.n_air);
end
