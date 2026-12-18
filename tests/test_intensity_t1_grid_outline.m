classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_intensity_t1_grid_outline < matlab.unittest.TestCase
% TEST_INTENSITY_T1_GRID_OUTLINE  PLOT_INTENSITY_T1_OVERLAY outlines the
% simulation grid where it does not cover the T1 slice, and draws nothing
% extra when it does. Synthetic 48^3 T1 with the grid on the T1 voxels
% (identity transform). The test inspects the figure's graphics objects,
% not the saved PNG: identical renders differ by a few hundred pixels on
% Windows runners (software OpenGL), so a pixel comparison is not reliable.
%
%   results = runtests('tests/test_intensity_t1_grid_outline.m');

    methods (Test)

        function test_outline_only_for_a_smaller_grid(tc)
            [p, planimg, intensity, res, peak] = overlay_setup(tc);
            % negative control: a grid that covers the whole slice draws no outline
            p.grid.dims = [48 48 48];
            tc.verifyEmpty(render(tc, p, planimg, intensity, res, peak), ...
                'a grid covering the slice draws no outline');
            p.grid.dims = [36 48 34];                       % ends inside the slice
            outline = render(tc, p, planimg, intensity, res, peak);
            tc.assertNumElements(outline, 1, 'the grid outline is drawn once');
            % drawn on the zero-padded slice mask: rows 1..36 (x), columns 1..34 (z)
            inside = false(50, 50);
            inside(2:37, 2:35) = true;
            tc.verifyEqual(outline.ZData > 0.5, inside, 'the outline encloses the grid on the slice');
        end

    end
end

function outline = render(tc, p, planimg, intensity, res, peak)
% Runs the overlay with figures kept (hidden) on close; returns the white
% dotted contours (grid outline) of the figure it made, after checking the PNG.
    before = findall(groot, 'Type', 'figure');
    old = get(groot, 'DefaultFigureCloseRequestFcn');
    set(groot, 'DefaultFigureCloseRequestFcn', @(f, ~) set(f, 'Visible', 'off'));
    restore = onCleanup(@() set(groot, 'DefaultFigureCloseRequestFcn', old));
    plot_intensity_t1_overlay(intensity, planimg, p, res, peak);
    clear restore
    fig = findall(groot, 'Type', 'figure');
    fig = fig(arrayfun(@(f) ~any(f == before), fig));
    tc.addTeardown(@() delete(fig(isvalid(fig))));
    tc.assertNumElements(fig, 1, 'the overlay makes one figure');
    tc.verifyTrue(isfile(fullfile(p.io.dir_img, sprintf('sub-%03d_%s_intensity_t1w%s.png', ...
        p.subject_id, p.simulation.medium, p.io.output_affix))), 'the PNG is saved');
    outline = findall(fig, 'Type', 'contour', 'LineStyle', ':');
    outline = outline(arrayfun(@(c) isequal(c.LineColor, [1 1 1]), outline));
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
