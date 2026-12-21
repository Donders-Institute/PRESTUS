classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_targeting_6db < matlab.unittest.TestCase
% TEST_TARGETING_6DB  -6 dB focal volume columns of the targeting analysis
%
% TARGETING_ANALYSIS reports the ITRUSST -6 dB volume (I >= peak/4, half the
% peak pressure) next to the -3 dB one: volume, centroid, and its error
% against the planned focus, split along and across the beam. With a long
% focal zone the -6 dB centroid lies deeper than the -3 dB one; a device whose
% focal depth setting marks the -6 dB FLHM centre then shows a -3 dB axial
% error even when it focuses as set (17 Dec PlanTUS demo: -10.3 mm, of which
% ~7 mm in free water). Synthetic masks on a 1 mm grid, beam along +z.
%
%   Run with:   results = runtests('tests/test_targeting_6db.m');
%
% See also: TARGETING_ANALYSIS, COMPUTE_FOCAL_METRICS

    properties
        tmp
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.tmp = tempname;
            mkdir(fullfile(tc.tmp, 'sub-001', 'nii'));
            tc.addTeardown(@() rmdir(tc.tmp, 's'));
        end
    end

    methods (Test)

        function sixDbCentroidMatchesTheSetting(tc)
            % -3 dB core z 26..34 (centroid voxel 30), -6 dB zone z 22..48
            % (centroid voxel 35): planned focus at voxel 35 -> -6 dB error 0,
            % -3 dB error 5 mm short.
            tc.writeMasks(26:34, 22:48);
            t = tc.analyse([20 20 35]);
            tc.verifyEqual(t.focus_error_axial_mm, -5, 'AbsTol', 1e-9, '-3 dB: 5 mm short');
            tc.verifyEqual(t.focus_error_6dB_mm, 0, 'AbsTol', 1e-9);
            tc.verifyEqual(t.focus_error_6dB_axial_mm, 0, 'AbsTol', 1e-9);
            tc.verifyEqual(t.focus_error_6dB_lateral_mm, 0, 'AbsTol', 1e-9);
            tc.verifyEqual([t.focal_centroid_6dB_ras_x t.focal_centroid_6dB_ras_y t.focal_centroid_6dB_ras_z], ...
                [19 19 34], 'AbsTol', 1e-9, 'RAS = voxel - 1 on this grid');
            tc.verifyEqual(t.focal_vol_6dB_T1w_mm3, 3 * 3 * 27, 'AbsTol', 1e-9);
        end

        function sixDbErrorSplitsAlongAndAcrossTheBeam(tc)
            tc.writeMasks(26:34, 22:48);
            t = tc.analyse([22 20 31]);   % 2 mm to the side, 4 mm deeper than the -6 dB centroid
            tc.verifyEqual(t.focus_error_6dB_axial_mm, 4, 'AbsTol', 1e-9, '+ = simulated focus deeper than planned');
            tc.verifyEqual(t.focus_error_6dB_lateral_mm, 2, 'AbsTol', 1e-9);
            tc.verifyEqual(t.focus_error_6dB_mm, sqrt(20), 'AbsTol', 1e-9);
        end

        function sixDbWithoutThreeDbMask(tc)
            % the -6 dB split does not depend on the -3 dB branch (empty -3 dB mask)
            tc.writeMasks(0, 22:48);
            t = tc.analyse([20 20 35]);
            tc.verifyTrue(isnan(t.focus_error_mm));
            tc.verifyEqual(t.focus_error_6dB_axial_mm, 0, 'AbsTol', 1e-9);
        end

        function noSixDbMaskGivesNaN(tc)
            % negative control: the -3 dB columns as before, the -6 dB ones NaN
            tc.writeMasks(26:34, []);
            t = tc.analyse([20 20 35]);
            tc.verifyEqual(t.focus_error_axial_mm, -5, 'AbsTol', 1e-9);
            tc.verifyTrue(isnan(t.focus_error_6dB_mm) && isnan(t.focus_error_6dB_axial_mm) && ...
                isnan(t.focus_error_6dB_lateral_mm) && isnan(t.focal_vol_6dB_T1w_mm3));
            tc.verifyTrue(all(isnan([t.focal_centroid_6dB_ras_x t.focal_centroid_6dB_ras_y t.focal_centroid_6dB_ras_z])));
        end

        function severalTargetsGiveNaN(tc)
            tc.writeMasks(26:34, 22:48);
            p = tc.params();
            t = targeting_analysis(p, 'PlannedFocus', [20 20 35; 20 40 35], ...
                'PlannedTrans', [20 20 1; 20 40 1], 'Write', false);
            tc.verifyTrue(isnan(t.focus_error_6dB_mm) && isnan(t.focus_error_6dB_axial_mm));
        end

    end

    methods
        function writeMasks(tc, z3, z6)
            % 3 x 3 voxel columns around (20, 20) over the given z ranges
            nii_dir = fullfile(tc.tmp, 'sub-001', 'nii');
            sz = [40 40 60];
            if ~isempty(z3)
                m = false(sz); m(19:21, 19:21, z3(z3 > 0)) = true;   % 0: an empty mask
                write_nii(fullfile(nii_dir, 'sub-001_layered_T1w_focal_mask_3dB'), uint8(m));
                I = single(m) * 30;
                write_nii(fullfile(nii_dir, 'sub-001_layered_T1w_Ipa'), I);
            end
            if ~isempty(z6)
                m = false(sz); m(19:21, 19:21, z6) = true;
                write_nii(fullfile(nii_dir, 'sub-001_layered_T1w_focal_mask_6dB'), uint8(m));
            end
        end

        function p = params(tc)
            p = struct('subject_id', 1, 'simulation', struct('medium', 'layered'), ...
                'io', struct('output_affix', '', 'dir_output', fullfile(tc.tmp, 'sub-001')), ...
                'placement', struct('mode', 'manual'), 'study', struct('condition', 'A'));
        end

        function t = analyse(tc, focus)
            t = targeting_analysis(tc.params(), 'PlannedFocus', focus, ...
                'PlannedTrans', [focus(1:2) 1], 'Write', false);
        end
    end
end

function write_nii(stem, vol)
% 1 mm grid, voxel 1 (MATLAB) at RAS 0 mm
    niftiwrite(vol, stem, 'Compressed', true);
    info = niftiinfo([stem '.nii.gz']);
    info.Transform = affine3d(eye(4));
    info.TransformName = 'Sform';
    niftiwrite(vol, stem, info, 'Compressed', true);
end
