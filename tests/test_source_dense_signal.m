classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_source_dense_signal < matlab.unittest.TestCase
% TEST_SOURCE_DENSE_SIGNAL  Unit tests for functions/source/source_dense_signal.m
%
% The block-wise build must give bit-identical values to the one-shot
% expression cast(W_src * double(all_cw), precision) it replaces, for every
% block size, element count, and precision, and must stop before allocating
% a matrix that does not fit.
%
%   Run with:   results = runtests('tests/test_source_dense_signal.m');

    properties (TestParameter)
        n_elem    = struct('single_element', 1, 'annular', 4, 'matrix', 128);
        precision = {'single', 'double'};
        blk_cols  = struct('one_col', 1, 'non_divisor', 37, 'all', Inf);
    end

    methods (Test, TestTags = {'cw_source'})

        function test_identical_to_one_shot(tc, n_elem, precision, blk_cols)
            rng(3);
            num_src = 20000; Nt = 300;
            [W, X] = make_inputs(num_src, n_elem, Nt, precision);
            ref = cast(W * double(X), precision);
            S = source_dense_signal(W, X, precision, ...
                'BlockBytes', min(blk_cols, Nt) * 8 * num_src, 'HeadroomGB', NaN);
            tc.verifyClass(S, precision);
            tc.verifyTrue(isequal(S, ref), 'block-wise source differs from the one-shot product');
        end

        function test_stops_when_too_large(tc)
            [W, X] = make_inputs(1000, 2, 100, 'single');   % 0.4 MB
            tc.verifyError(@() source_dense_signal(W, X, 'single', 'HeadroomGB', 1e-4), ...
                'PRESTUS:sourceMemory');
        end

        function test_headroom_found_on_slurm(tc)
            % the automatic memory check needs the job's cgroup limit; on SLURM it must be readable
            tc.assumeNotEmpty(getenv('SLURM_JOB_ID'), 'not in a SLURM job');
            [W, X] = make_inputs(1000, 2, 100, 'single');
            [~, info] = source_dense_signal(W, X, 'single');
            tc.verifyTrue(isfinite(info.headroom_gb) && info.headroom_gb > 0, ...
                sprintf('free memory not found in the job cgroup (headroom %g GB)', info.headroom_gb));
        end

        function test_runs_when_it_fits(tc)
            % negative control for the memory stop
            [W, X] = make_inputs(1000, 2, 100, 'single');
            S = source_dense_signal(W, X, 'single', 'HeadroomGB', 1);
            tc.verifySize(S, [1000 100]);
        end

    end
end

function [W, X] = make_inputs(num_src, n_elem, Nt, precision)
% Sparse weights with overlapping element footprints, as kWaveArray gives
% near element edges, and sinusoidal drives with per-element phase.
nnz_per = max(1, round(num_src / n_elem * 1.5));
ii = []; jj = [];
for e = 1:n_elem
    ii = [ii; randi(num_src, nnz_per, 1)]; %#ok<AGROW>
    jj = [jj; repmat(e, nnz_per, 1)];       %#ok<AGROW>
end
W = sparse(ii, jj, randn(numel(ii), 1), num_src, n_elem);
t = (0:Nt-1) * 1e-8;
X = cast(sin(2*pi*5e5*t + 2*pi*rand(n_elem, 1)) .* (0.5 + rand(n_elem, 1)), precision);
end
