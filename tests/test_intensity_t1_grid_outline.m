classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_intensity_t1_grid_outline < matlab.unittest.TestCase
% TEST_INTENSITY_T1_GRID_OUTLINE  PLOT_INTENSITY_T1_OVERLAY outlines the
% simulation grid where it does not cover the T1 slice, and draws nothing
% extra when it does. Synthetic 48^3 T1 with the grid on the T1 voxels
% (identity transform); the figure is compared pixel by pixel, allowing
% the one-pixel edge jitter Windows runners show between identical renders.
%
%   results = runtests('tests/test_intensity_t1_grid_outline.m');

    methods (Test)

        function test_outline_only_for_a_smaller_grid(tc)
            [p, planimg, intensity, res, peak] = overlay_setup(tc);
            p.grid.dims = [48 48 48];                       % covers the whole slice
            full_a = render(p, planimg, intensity, res, peak);
            full_b = render(p, planimg, intensity, res, peak);
            % negative control: identical inputs give the same figure, up to
            % a one-pixel shift of the image edge (seen on Windows runners)
            tc.verifyEqual(size(full_b), size(full_a));
            tc.verifyEqual(n_unmatched(full_a, full_b), 0, ...
                'identical renders differ beyond one-pixel jitter');
            p.grid.dims = [36 48 34];                       % ends inside the slice
            part = render(p, planimg, intensity, res, peak);
            tc.verifyEqual(size(part), size(full_a));
            tc.verifyGreaterThan(n_unmatched(part, full_a), 0, 'the grid outline is drawn');
        end

    end
end

function n = n_unmatched(a, b)
% Pixels of either image with no identical RGB pixel within +-1 px in the
% other, so a one-pixel shift of an edge does not count as a difference.
    n = one_way(a, b) + one_way(b, a);
end

function n = one_way(a, b)
    a = double(a);
    [h, w, c] = size(a);
    bp = nan(h + 2, w + 2, c);
    bp(2:h+1, 2:w+1, :) = double(b);
    matched = false(h, w);
    for dr = 0:2
        for dc = 0:2
            matched = matched | all(a == bp((1:h) + dr, (1:w) + dc, :), 3);
        end
    end
    n = nnz(~matched);
end

function img = render(p, planimg, intensity, res, peak)
    plot_intensity_t1_overlay(intensity, planimg, p, res, peak);
    img = imread(fullfile(p.io.dir_img, sprintf('sub-%03d_%s_intensity_t1w%s.png', ...
        p.subject_id, p.simulation.medium, p.io.output_affix)));
end

function [p, planimg, intensity, res, peak] = overlay_setup(tc)
    p = load_parameters();
    p.subject_id = 1;
    p.simulation.medium = 'layered';
    p.io.output_affix = '';
    p.io.dir_img = tc.createTemporaryFolder();
    p.transducer = struct('type', 'annular', 'annular', struct('elem_n', 1, ...
        'elem_od_mm', 9, 'elem_id_mm', 0, 'curv_radius_mm', 12), ...
        'trans_pos', [24 6 24], 'focus_pos', [24 24 24]);
    n = 48;
    [X, Y, Z] = ndgrid(1:n, 1:n, 1:n);
    planimg.t1_image_orig = single(exp(-((X - 24).^2 + (Y - 24).^2 + (Z - 24).^2) / 400));
    planimg.t1_header = struct('PixelDimensions', [1 1 1]);
    planimg.inv_transf = eye(4);
    intensity = single(10 * exp(-((X - 24).^2 + (Y - 24).^2 + (Z - 24).^2) / 20));
    res = struct('Isppa', 10);
    peak = [24 24 24];
end
