function pml = fft_pml_size(n, pml_range, max_prime)
% FFT_PML_SIZE  Thinnest PML that keeps grid + PML FFT-friendly, per dimension
%
% k-Wave runs its FFTs on the grid plus the PML on both sides (PMLInside=false).
% For each grid size n this returns the thinnest PML in pml_range for which
% n + 2*pml has no prime factor above max_prime, i.e. the smallest FFT size
% that FFTW and cuFFT handle with their fast small-prime kernels. When no
% thickness in the range qualifies, it falls back to k-Wave's rule
% (getOptimalPMLSize): the thickness whose n + 2*pml has the smallest largest
% prime factor, the thinnest on ties.
%
% Use as:
%   pml = fft_pml_size(n)
%   pml = fft_pml_size(n, pml_range, max_prime)
%
% Input:
%   n         - [1 x D] grid size per dimension [grid points]
%   pml_range - [1 x 2] search range [min max] [grid points] (default: [10 40], k-Wave's default)
%   max_prime - largest prime factor allowed in n + 2*pml (default: 7)
%
% Output:
%   pml - [1 x D] PML thickness per dimension [grid points]
%
% See also: FFT_GRID_SIZE, KWAVE_PML_SETTINGS, GETOPTIMALPMLSIZE

arguments
    n (1,:) {mustBeInteger, mustBePositive}
    pml_range = []
    max_prime (1,1) {mustBeInteger, mustBePositive} = 7
end

    if isempty(pml_range); pml_range = [10 40]; end
    pml_range = round(double(pml_range));
    candidates = pml_range(1):pml_range(end);
    pml = zeros(size(n));
    for d = 1:numel(n)
        largest = arrayfun(@(p) max(factor(n(d) + 2*p)), candidates);
        ok = find(largest <= max_prime, 1);
        if isempty(ok)
            [~, ok] = min(largest);   % first minimum: the thinnest layer
        end
        pml(d) = candidates(ok);
    end
end
