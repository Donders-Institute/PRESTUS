function [n, pml] = fft_grid_size(n_min, max_expand, pml_range, max_prime)
% FFT_GRID_SIZE  Grid size and PML thickness chosen together for fast FFTs
%
% k-Wave runs its FFTs on the grid plus the PML on both sides (PMLInside=false);
% the thermal solver runs them on the grid alone. Both should therefore have
% only small prime factors. Per dimension, among the grid sizes in
% [n_min, n_min + max_expand] with no prime factor above max_prime, this picks
% the one with the smallest grid + 2*PML, where the PML is the thinnest in
% pml_range that keeps the sum small-prime too (FFT_PML_SIZE); ties go to the
% smaller grid. Choosing the two separately (FIND_MIN_FACTOR, then k-Wave's
% getOptimalPMLSize) can enlarge the same dimension twice.
% A dimension with no small-prime size in the range falls back to
% FIND_MIN_FACTOR for the grid and FFT_PML_SIZE for the PML.
%
% Use as:
%   [n, pml] = fft_grid_size(n_min, max_expand)
%   [n, pml] = fft_grid_size(n_min, max_expand, pml_range, max_prime)
%
% Input:
%   n_min      - [1 x D] smallest admissible grid size per dimension [grid points]
%   max_expand - largest enlargement per dimension [grid points]
%   pml_range  - [1 x 2] PML search range [min max]; a fixed thickness p as
%                [p p] (default: [10 40])
%   max_prime  - largest prime factor allowed (default: 7)
%
% Output:
%   n   - [1 x D] grid size per dimension
%   pml - [1 x D] PML thickness per dimension
%
% See also: FFT_PML_SIZE, FIND_MIN_FACTOR, PREPROC_CROP_GRID

arguments
    n_min (1,:) {mustBeInteger, mustBePositive}
    max_expand (1,1) {mustBeInteger, mustBeNonnegative}
    pml_range = []
    max_prime (1,1) {mustBeInteger, mustBePositive} = 7
end

    if isempty(pml_range); pml_range = [10 40]; end
    n = zeros(size(n_min));
    pml = zeros(size(n_min));
    for d = 1:numel(n_min)
        best_total = Inf;
        for cand = n_min(d):(n_min(d) + max_expand)
            if max(factor(cand)) > max_prime; continue; end
            p = fft_pml_size(cand, pml_range, max_prime);
            if max(factor(cand + 2*p)) > max_prime; continue; end
            if cand + 2*p < best_total
                best_total = cand + 2*p;
                n(d) = cand;
                pml(d) = p;
            end
        end
        if isinf(best_total)
            n(d) = find_min_factor(n_min(d), n_min(d) + max_expand);
            pml(d) = fft_pml_size(n(d), pml_range, max_prime);
        end
    end
end
