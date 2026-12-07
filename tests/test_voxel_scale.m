classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_voxel_scale < matlab.unittest.TestCase
% TEST_VOXEL_SCALE  Images with anisotropic voxels keep their physical geometry on the grid.
%
% VOXEL_SCALE gives one factor per axis; the rescale and the beam-aligned
% rotation use it, so a cube stays a cube and the transducer-focus distance
% keeps its length in mm. Negative controls: one factor for all axes (the
% first voxel dimension) stretches the image and the beam.
%
% Run with:   results = runtests('tests/test_voxel_scale.m');

    properties
        p
        hdr
    end

    methods (TestMethodSetup)
        function setup(tc)
            % the montage draws the transducer: parameters with a defined one
            tc.assumeTrue(exist('makeBowl', 'file') > 0, 'k-Wave (makeBowl) not on the path.');
            tc.p = make_minimal_parameters(tempname());
            tc.addTeardown(@() rmdir(tc.p.path.sim, 's'));
            tc.p.grid.resolution_mm = 0.5;
            tc.hdr = struct('PixelDimensions', [1 0.5 0.5], 'ImageSize', [40 40 40]);
        end
    end

    methods (Test)
        function test_scale_per_axis(tc)
            h = struct('PixelDimensions', [0.9 0.8984 0.8984]);
            tc.verifyEqual(voxel_scale(h, 0.5), [0.9 0.8984 0.8984] / 0.5, 'AbsTol', 1e-12);
            h2 = struct('PixelDimensions', [0.7 0.7]);           % 2D image
            tc.verifyEqual(voxel_scale(h2, 0.5), [1.4 1.4 1.4], 'AbsTol', 1e-12);
        end

        function test_rescale_keeps_physical_size(tc)
            % a 10 mm cube in [1 0.5 0.5] mm voxels: 10 x 20 x 20 voxels
            img = zeros(40, 40, 40);
            img(16:25, 11:30, 11:30) = 1;
            tp = [20 20 2]; fp = [20 20 38];
            out = preproc_rescale_only(img, tc.hdr, tp, fp, voxel_scale(tc.hdr, 0.5), tc.p);
            ext = extent(out);
            tc.verifyLessThanOrEqual(abs(ext - 20), 1, 'the cube is 20 grid voxels (10 mm) along every axis');
            % negative control: one factor (first voxel dimension) for all axes
            out1 = preproc_rescale_only(img, tc.hdr, tp, fp, tc.hdr.PixelDimensions(1) / 0.5, tc.p);
            tc.verifyGreaterThan(extent(out1) - ext, [-1 15 15], 'one factor stretches the 0.5 mm axes twofold');
        end

        function test_align_keeps_beam_length_and_direction(tc)
            % transducer and focus 10 voxels apart in x (10 mm) and 20 in z (10 mm):
            % 14.1 mm apart, at 45 degrees in mm (63 degrees in voxel units)
            img = zeros(40, 40, 40); img(5:35, 5:35, 5:35) = 1;
            tp = [10 20 10]; fp = [20 20 30];
            d_mm = norm(([20 20 30] - [10 20 10]) .* tc.hdr.PixelDimensions);
            [~, tpn, fpn] = preproc_align_to_focal_axis(img, tc.hdr, tp, fp, voxel_scale(tc.hdr, 0.5), tc.p);
            tc.verifyLessThanOrEqual(abs(tpn(1:2) - fpn(1:2)), 1.5, 'the beam lies along the grid z axis');
            tc.verifyEqual(norm(fpn - tpn) * 0.5, d_mm, 'AbsTol', 1, 'the beam keeps its length in mm');
            % negative control: one factor for all axes lengthens the beam
            [~, tp1, fp1] = preproc_align_to_focal_axis(img, tc.hdr, tp, fp, tc.hdr.PixelDimensions(1) / 0.5, tc.p);
            tc.verifyGreaterThan(norm(fp1 - tp1) * 0.5 - d_mm, 5, 'one factor overstates the distance');
        end

        function test_fill_value_override(tc)
            % every resampler marks grid voxels outside the image with
            % fill_value_override (NaN for the CT); without it they are 0
            img = zeros(40, 40, 40, 'int16') - 1000;       % a CT of air, integer HU
            img(10:30, 10:30, 10:30) = 40;
            tp = [12 20 4]; fp = [20 20 38]; s = voxel_scale(tc.hdr, 0.5);   % oblique beam
            fns = {@preproc_rescale_only, @preproc_align_to_focal_axis, @preproc_align_to_mean_focal_axis};
            for k = 1:numel(fns)
                nm = func2str(fns{k});
                p = tc.p; p.interpolation_override = 'linear'; p.fill_value_override = NaN;
                out = fns{k}(img, tc.hdr, tp, fp, s, p);
                gap = isnan(out);
                tc.verifyTrue(any(gap, 'all'), [nm ': NaN outside the image']);
                tc.verifyTrue(all(out(~gap) <= 40 & out(~gap) >= -1000), [nm ': HU inside the image in range']);
                p = rmfield(p, 'fill_value_override');      % negative control: default fill 0
                out0 = fns{k}(img, tc.hdr, tp, fp, s, p);
                tc.verifyFalse(any(isnan(out0), 'all'), [nm ': default has no NaN']);
                tc.verifyTrue(all(out0(gap) == 0), [nm ': the default fills the same voxels with 0 HU']);
                tc.verifyEqual(double(out0(~gap)), double(out(~gap)), 'AbsTol', 0.5, [nm ': same HU inside the image']);
            end
        end

        function test_bad_scale_errors(tc)
            img = zeros(10, 10, 10);
            tc.verifyError(@() preproc_rescale_only(img, tc.hdr, [5 5 1], [5 5 9], [1 1], tc.p), ...
                'PRESTUS:preproc:scale');
        end
    end
end

function e = extent(img)
% number of voxels spanned by the nonzero region along each axis
    e = zeros(1, 3);
    for d = 1:3
        other = setdiff(1:3, d);
        proj = squeeze(any(any(img > 0.5, other(1)), other(2)));
        e(d) = nnz(proj);
    end
end
