function [pml, pml_alpha] = kwave_pml_settings(parameters, kgrid)
% KWAVE_PML_SETTINGS  PML size and absorption for a k-Wave run (PML outside the grid)
%
% Resolves grid.pml_size: a number is used as given; 'auto' is resolved over
% grid.pml_size_range (k-Wave's [10, 40] when unset). With grid.fft_sizing
% 'joint' (default) it is the thinnest layer that keeps grid + 2*PML free of
% prime factors above 7 (FFT_PML_SIZE), the size PREPROC_CROP_GRID chose the
% grid for; with 'separate', k-Wave's getOptimalPMLSize. Axisymmetric grids
% (grid.axisymmetric = 1) always use getOptimalPMLSize with the 'WSWA' option.
% pml_alpha is grid.pml_alpha, or [] for k-Wave's default (2).
%
% Use as:
%   [pml, pml_alpha] = kwave_pml_settings(parameters, kgrid)
%
% Input:
%   parameters - PRESTUS config (grid.pml_size, grid.pml_size_range,
%                grid.pml_alpha, grid.axisymmetric, grid.fft_sizing)
%   kgrid      - kWaveGrid of the run
%
% Output:
%   pml       - PML size [grid points], scalar or one value per dimension
%   pml_alpha - PML absorption [Nepers per grid point], or []
%
% See also: ACOUSTIC_WRAPPER, REVERSE_POINT_SOURCE_FIELD, RESOLVE_JWAVE_PML_SIZE, FFT_PML_SIZE

pml = parameters.grid.pml_size;
if (ischar(pml) || isstring(pml)) && strcmp(pml, 'auto')
    axisym = isfield(parameters.grid, 'axisymmetric') && parameters.grid.axisymmetric == 1;
    pml_range = [];   % k-Wave default [10, 40]
    if isfield(parameters.grid, 'pml_size_range'); pml_range = parameters.grid.pml_size_range; end
    joint = ~isfield(parameters.grid, 'fft_sizing') || isempty(parameters.grid.fft_sizing) || ...
        strcmp(char(parameters.grid.fft_sizing), 'joint');
    if axisym
        pml = getOptimalPMLSize(kgrid, pml_range, 'WSWA');
    elseif joint
        dims = [kgrid.Nx, kgrid.Ny, kgrid.Nz];
        pml = fft_pml_size(dims(1:kgrid.dim), pml_range);
    else
        pml = getOptimalPMLSize(kgrid, pml_range);
    end
else
    pml = double(pml);
end

pml_alpha = [];
if isfield(parameters.grid, 'pml_alpha') && ~isempty(parameters.grid.pml_alpha)
    pml_alpha = parameters.grid.pml_alpha;
end
end
