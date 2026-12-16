classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_thermal_probe_index < matlab.unittest.TestCase
% TEST_THERMAL_PROBE_INDEX  Voxels whose temperature the thermal stage records every step.
%
% Every combination of grid dimensionality (2D, 3D), number of transducers
% (1, 2), extra points (none, one, several), and T1-to-grid mapping (none, as
% on phantom and water grids; an affine with an axis swap, scaling, and
% shift): the indices address exactly the requested voxels, transducer foci
% come first, extra points given in T1 voxels land on their grid voxels, names
% match. Points outside the grid or with the wrong number of coordinates are
% dropped with prestus:thermalProbeOutside (negative control: no warning
% when all are inside). No k-Wave run, no subject data.
%
%   results = runtests('tests/test_thermal_probe_index.m');

    properties (TestParameter)
        grid    = struct('grid_3d', [40 30 20], 'grid_2d', [50 25]);
        n_tx    = struct('one', 1, 'two', 2);
        extra   = struct('none', 0, 'one', 1, 'several', 3);
        mapping = struct('none', 'none', 'affine', 'affine');
    end

    methods (Test)

        function test_indices_address_points(tc, grid, n_tx, extra, mapping)
            [p, want, transf] = make_params(grid, n_tx, extra, mapping);
            T = reshape(1:prod(grid), grid);          % value = linear index
            [idx, vox, names] = tc.verifyWarningFree(@() thermal_probe_index(p, grid, transf));
            tc.verifySize(idx, [n_tx + extra, 1]);
            tc.verifySize(vox, [n_tx + extra, numel(grid)]);
            for k = 1:numel(idx)
                c = num2cell(vox(k, :));
                tc.verifyEqual(T(idx(k)), T(c{:}), sprintf('Point %d not addressed.', k));
            end
            for ti = 1:n_tx
                tc.verifyEqual(vox(ti, :), p.transducer(ti).focus_pos);
                tc.verifyEqual(names{ti}, sprintf('focus_t%d', ti));
            end
            for k = 1:extra
                tc.verifyEqual(vox(n_tx + k, :), want(k, :), sprintf('point_%d not on its grid voxel.', k));
                tc.verifyEqual(names{n_tx + k}, sprintf('point_%d', k));
            end
        end

        function test_outside_points_dropped(tc, grid)
            [p, ~, transf] = make_params(grid, 1, 2, 'none');
            p.thermal.record_pos(1, :) = grid + 1;                  % outside
            p.thermal.record_pos(2, 1) = 0;                         % outside
            [idx, ~, names] = tc.verifyWarning(@() thermal_probe_index(p, grid, transf), 'prestus:thermalProbeOutside');
            tc.verifySize(idx, [1 1]);
            tc.verifyEqual(names, {'focus_t1'});
        end

        function test_wrong_dimensionality_dropped(tc)
            [p, ~, transf] = make_params([40 30 20], 1, 0, 'none');
            p.transducer(1).focus_pos = [5 5];                          % 2 coordinates on a 3D grid
            [idx, ~, ~] = tc.verifyWarning(@() thermal_probe_index(p, [40 30 20], transf), 'prestus:thermalProbeOutside');
            tc.verifyEmpty(idx);
        end

        function test_no_points(tc)
            p = struct('thermal', struct('record_pos', []));
            [idx, vox, names] = thermal_probe_index(p, [10 10 10], eye(4));
            tc.verifyEmpty(idx); tc.verifySize(vox, [0 3]); tc.verifyEmpty(names);
        end

    end
end

function [p, want, transf] = make_params(grid, n_tx, extra, mapping)
% Foci (grid voxels) and extra points spread over the grid, all inside. want:
% the extra points' grid voxels; p.thermal.record_pos holds them in T1
% voxels, i.e. mapped back through the inverse of transf.
    nd = numel(grid);
    for ti = 1:n_tx
        p.transducer(ti).focus_pos = max(1, round(grid .* (0.2 + 0.3 * ti) / 1.2));
    end
    want = zeros(extra, nd);
    for k = 1:extra
        want(k, :) = max(1, round(grid .* k / (extra + 1)));
    end
    if strcmp(mapping, 'none')
        transf = [];
        P = want;
    else
        % grid = [t1 1] * transf: swap the first two axes, scale 1.5, shift
        A = zeros(nd); A(1, 2) = 1.5; A(2, 1) = 1.5;
        if nd == 3; A(3, 3) = 1.5; end
        transf = eye(nd + 1); transf(1:nd, 1:nd) = A; transf(nd + 1, 1:nd) = 2 - (1:nd);
        P = ([want ones(extra, 1)] / transf);
        P = P(:, 1:nd);
    end
    p.thermal.record_pos = P;
end
