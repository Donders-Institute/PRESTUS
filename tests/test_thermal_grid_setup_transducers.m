classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_thermal_grid_setup_transducers < matlab.unittest.TestCase
% TEST_THERMAL_GRID_SETUP_TRANSDUCERS  Every transducer's positions on the thermal grid.
%
% Every combination of thermal resolution (same as acoustic, coarser), thermal
% FOV (full, cropped around transducer 1's focus), and number of transducers
% (1, 2, 3): each focus is marked in the acoustic label map by its own label,
% and after THERMAL_GRID_SETUP the resampled label map holds that label at the
% transducer's thermal-grid focus, so the focus moved with the grid. The focus
% voxels THERMAL_PROBE_INDEX records on the thermal grid are the same voxels.
% Transducer positions stay inside the grid. A focus outside a cropped FOV is
% kept outside with thermal_grid_setup:focusOutside and is not recorded
% (negative control: no warning when every focus is inside). No k-Wave run, no
% subject data.
%
%   results = runtests('tests/test_thermal_grid_setup_transducers.m');

    properties (Constant)
        AC_DIMS = [60 50 40];   % acoustic grid [voxels], 1 mm
        FOCI    = [30 25 20; 36 29 23; 25 21 17];   % acoustic voxels, all within 15 mm of the first
    end

    properties (TestParameter)
        res  = struct('same', 1, 'coarser', 2);          % thermal resolution [mm]
        fov  = struct('full', [], 'cropped', [32 32 32]); % grid.thermal_fov_mm
        n_tx = struct('one', 1, 'two', 2, 'three', 3);
    end

    methods (Test)

        function test_foci_follow_grid(tc, res, fov, n_tx)
            [p, planimg, med, masks] = make_inputs(tc, res, fov, tc.FOCI(1:n_tx, :));
            [~, ~, masks_th, p_th] = tc.verifyWarningFree(@() thermal_grid_setup(p, planimg, med, masks, ...
                p.transducer(1).trans_pos, p.transducer(1).focus_pos));
            dims_th = size(masks_th);
            tc.verifyEqual(p_th.grid.dims, dims_th);
            for ti = 1:n_tx
                f = p_th.transducer(ti).focus_pos;
                tc.verifyTrue(all(f >= 1 & f <= dims_th), sprintf('Focus %d outside the thermal grid.', ti));
                tc.verifyEqual(double(masks_th(f(1), f(2), f(3))), 10 + ti, ...
                    sprintf('Thermal focus of transducer %d is not on its marked voxel.', ti));
                t = p_th.transducer(ti).trans_pos;
                tc.verifyTrue(all(t >= 1 & t <= dims_th), sprintf('Transducer %d position outside the grid.', ti));
            end
            [~, vox, names] = tc.verifyWarningFree(@() thermal_probe_index(p_th, dims_th, []));
            tc.verifyEqual(vox, vertcat(p_th.transducer.focus_pos));
            tc.verifyEqual(names', arrayfun(@(ti) sprintf('focus_t%d', ti), 1:n_tx, 'UniformOutput', false));
        end

        function test_focus_outside_cropped_fov(tc, res)
            foci = [tc.FOCI(1, :); 56 25 20];                % second focus 26 mm from the first
            [p, planimg, med, masks] = make_inputs(tc, res, [32 32 32], foci);
            [~, ~, masks_th, p_th] = tc.verifyWarning(@() thermal_grid_setup(p, planimg, med, masks, ...
                p.transducer(1).trans_pos, p.transducer(1).focus_pos), 'thermal_grid_setup:focusOutside');
            dims_th = size(masks_th);
            f2 = p_th.transducer(2).focus_pos;
            tc.verifyTrue(any(f2 > dims_th), 'Focus outside the FOV was clamped onto the grid.');
            [~, ~, names] = tc.verifyWarning(@() thermal_probe_index(p_th, dims_th, []), ...
                'prestus:thermalProbeOutside');
            tc.verifyEqual(names, {'focus_t1'});
        end

    end
end

function [p, planimg, med, masks] = make_inputs(tc, res, fov, foci)
% Acoustic grid with each focus marked by label 10 + ti in a 5-voxel cube
% (larger than the coarsening, so nearest-neighbour resampling keeps it).
    dims = tc.AC_DIMS;
    masks = zeros(dims, 'int16');
    for ti = 1:size(foci, 1)
        c = foci(ti, :);
        masks(c(1)-2:c(1)+2, c(2)-2:c(2)+2, c(3)-2:c(3)+2) = 10 + ti;
    end
    med = struct('sound_speed', 1500 * ones(dims, 'single'), 'alpha_power', 1.43);
    planimg = struct('transf', eye(4));
    p = struct();
    p.grid.dims = dims;
    p.grid.resolution_mm = 1;
    p.grid.thermal_resolution_mm = res;
    p.grid.thermal_fov_mm = fov;
    for ti = 1:size(foci, 1)
        p.transducer(ti).trans_pos = [foci(ti, 1:2), 2];   % near the grid edge
        p.transducer(ti).focus_pos = foci(ti, :);
    end
end
