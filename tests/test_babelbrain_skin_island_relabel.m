classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_babelbrain_skin_island_relabel < matlab.unittest.TestCase
% TEST_BABELBRAIN_SKIN_ISLAND_RELABEL  BabelBrain's skin-island -> brain step (babelbrain.skin_island_relabel).
%
% Synthetic label volume: a scalp shell cut by a wall into a large far-field
% piece and a smaller near-field piece (as cropping does), plus two small skin
% islands between skull and brain, one touching another only at a corner
% (26-connected, not 6-connected). Every mode is checked against the same
% volume; 'off' and a volume without skin are the negative controls.
%
%   results = runtests('tests/test_babelbrain_skin_island_relabel.m');

    properties (TestParameter)
        mode = {'off', 'largest', 'box10'}
    end

    methods (Test)
        function test_modes(tc, mode)
            [L, m] = tc.phantom();
            [out, info] = babelbrain_skin_island_relabel(L, mode);
            tc.verifyClass(out, class(L));
            % non-skin labels never change
            tc.verifyEqual(out(L ~= 1), L(L ~= 1));
            % the largest piece always stays skin
            tc.verifyTrue(all(out(m.far) == 1));
            switch mode
                case 'off'
                    tc.verifyEqual(out, L);
                    tc.verifyEqual(info.vox_relabelled, 0);
                case 'largest'
                    tc.verifyTrue(all(out(m.near) == 4));
                    tc.verifyTrue(all(out(m.islands) == 4));
                    tc.verifyEqual(info.n_components, 3);   % corner-touching islands are one component
                case 'box10'
                    tc.verifyTrue(all(out(m.near) == 1), 'near-field scalp (>= 10 % of largest) must stay skin');
                    tc.verifyTrue(all(out(m.islands) == 4));
                    tc.verifyEqual(info.n_relabelled, 1);
            end
            tc.verifyEqual(info.vox_relabelled, nnz(out == 4) - nnz(L == 4));
        end

        function test_no_skin_unchanged(tc, mode)
            L = zeros(10, 10, 10, 'uint8'); L(3:7, 3:7, 3:7) = 4; L(2, :, :) = 2;
            tc.verifyEqual(babelbrain_skin_island_relabel(L, mode), L);
        end

        function test_unknown_mode_errors(tc)
            tc.verifyError(@() babelbrain_skin_island_relabel(zeros(3, 3, 3, 'uint8'), 'all'), ...
                'babelbrain_skin_island_relabel:mode');
        end
    end

    methods (Static, Access = private)
        function [L, m] = phantom()
            n = 40;
            [x, y, z] = ndgrid(1:n, 1:n, 1:n);
            r = sqrt((x - 20.5).^2 + (y - 20.5).^2 + (z - 20.5).^2);
            L = zeros(n, n, n, 'uint8');
            L(r < 18) = 1;              % scalp
            L(r < 15) = 2;              % skull
            L(r < 12) = 4;              % brain
            L(:, :, 27:28) = 0;         % wall: splits the scalp into two pieces
            m.far  = L == 1 & z < 27;
            m.near = L == 1 & z > 28;
            % two skin islands touching at one corner, inside the brain
            L(18:19, 18:19, 18:19) = 1;
            L(20, 20, 20) = 1;
            m.islands = false(n, n, n);
            m.islands(18:19, 18:19, 18:19) = true;
            m.islands(20, 20, 20) = true;
            assert(nnz(m.near) >= 0.1 * nnz(m.far) && nnz(m.near) < nnz(m.far));
        end
    end
end
