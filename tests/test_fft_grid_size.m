classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_fft_grid_size < matlab.unittest.TestCase
% TEST_FFT_GRID_SIZE  FFT_GRID_SIZE and FFT_PML_SIZE: grid and grid + 2*PML
% both small-prime, never more points than the separate sizing
% (FIND_MIN_FACTOR, then getOptimalPMLSize), fixed PML thickness honoured,
% and the fallbacks when no small-prime size exists in the range.
%
%   results = runtests('tests/test_fft_grid_size.m');

    methods (Test)

        function test_sweep_small_prime_and_not_larger_than_separate(tc)
            for n_min = 40:400
                [n, p] = fft_grid_size(n_min, 40);
                tc.verifyGreaterThanOrEqual(n, n_min);
                tc.verifyLessThanOrEqual(n, n_min + 40);
                tc.verifyTrue(p >= 10 && p <= 40, sprintf('PML in range at n_min = %d', n_min));
                tc.verifyLessThanOrEqual(max(factor(n)), 7, sprintf('grid small-prime at n_min = %d', n_min));
                tc.verifyLessThanOrEqual(max(factor(n + 2*p)), 7, sprintf('grid + PML small-prime at n_min = %d', n_min));
                % the separate sizing, where its result is small-prime too
                n_sep = find_min_factor(n_min, n_min + 40);
                p_sep = getOptimalPMLSize(n_sep, [10 40]);
                if max(factor(n_sep)) <= 7 && max(factor(n_sep + 2*p_sep)) <= 7
                    tc.verifyLessThanOrEqual(n + 2*p, n_sep + 2*p_sep, ...
                        sprintf('joint sizing larger than separate at n_min = %d', n_min));
                end
            end
        end

        function test_vector_input_per_dimension(tc)
            n_min = [97 150 211];
            [n, p] = fft_grid_size(n_min, 40);
            for d = 1:3
                [n_d, p_d] = fft_grid_size(n_min(d), 40);
                tc.verifyEqual([n(d) p(d)], [n_d p_d]);
            end
        end

        function test_fixed_pml_thickness(tc)
            for n_min = 60:5:300
                [n, p] = fft_grid_size(n_min, 40, [20 20]);
                tc.verifyEqual(p, 20);
                tc.verifyLessThanOrEqual(max(factor(n + 40)), 7);
            end
        end

        function test_no_expansion_keeps_the_size(tc)
            % 211 is prime: no small-prime size in [211, 211]; the grid stays, the PML still adapts
            [n, p] = fft_grid_size(211, 0);
            tc.verifyEqual(n, 211);
            tc.verifyEqual(p, fft_pml_size(211));
            % negative control: a small-prime size is kept as it is
            tc.verifyEqual(fft_grid_size(210, 0), 210);
        end

        function test_pml_fallback_matches_kwave(tc)
            % 201 + 2*[10 11] = 221 (13*17), 223 (prime): none small-prime
            tc.verifyEqual(fft_pml_size(201, [10 11]), getOptimalPMLSize(201, [10 11]));
            % negative control: with a small-prime option it takes the thinnest
            % (220 = 2^2*5*11 and 222 = 2*3*37 are not; 224 = 2^5*7 is)
            tc.verifyEqual(fft_pml_size(200, [10 40]), 12);
        end

    end
end
