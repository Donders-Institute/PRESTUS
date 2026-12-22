classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_tp_head_clearance < matlab.unittest.TestCase
% TEST_TP_HEAD_CLEARANCE  Transducer inside the head (TP_HEAD_CLEARANCE, CHECK_TRANSDUCER_HEAD_CLEARANCE).
%
% A spherical head (radius 40 mm, 1 mm voxels, label 2 in water label 1) and a
% CTX-500-like bowl (exit plane 10.56 mm in front of the apex, aperture
% radius 30.4 mm) on the +z axis. Poses: exit plane 5 mm off the scalp, apex
% on the scalp (exit plane 10.56 mm deep), within the tolerance, wholly inside
% the head, and pointing away. The pipeline check errors only past
% placement.max_head_overlap_mm and skips water and axisymmetric runs. With
% placement.head_overlap_action 'shift' it warns and returns the overlap as the
% outward shift; SHIFT_TRANSDUCERS_OUTWARD then clears the check, while
% saturated, matrix and over-limit overlaps still stop the run.
%
%   results = runtests('tests/test_tp_head_clearance.m');

    properties (Constant)
        C = [61 61 61];        % head centre (voxels)
        R = 40;                % head radius (mm = voxels)
        EXIT = 63.2 - 52.64;   % apex to exit plane (mm)
    end

    methods (Test)

        function gap_off_the_scalp(tc)
            [m, g] = head(tc);
            tp = tc.C + [0 0 tc.R + 5 + tc.EXIT];             % exit plane 5 mm off the pole
            out = tp_head_clearance(m, 1, tp, [0 0 -1], g, 1);
            tc.verifyEqual(out.gap_mm, 5, 'AbsTol', 1);
            tc.verifyFalse(out.saturated);
            tc.verifyEqual(out.radius_mm, 30.4, 'AbsTol', 1e-9);
        end

        function apex_on_the_scalp_overlaps(tc)
            [m, g] = head(tc);
            tp = tc.C + [0 0 tc.R];                            % the lateral e2e run on Ernie
            out = tp_head_clearance(m, 1, tp, [0 0 -1], g, 1);
            tc.verifyEqual(out.gap_mm, -tc.EXIT, 'AbsTol', 1);
            tc.verifyFalse(out.saturated);
        end

        function inside_the_head_is_saturated(tc)
            [m, g] = head(tc);
            out = tp_head_clearance(m, 1, tc.C, [0 0 -1], g, 1);
            tc.verifyLessThan(out.gap_mm, -tc.EXIT);
            tc.verifyTrue(out.saturated);
        end

        function pointing_away_finds_no_head(tc)
            [m, g] = head(tc);
            tp = tc.C + [0 0 tc.R + 5 + tc.EXIT];
            out = tp_head_clearance(m, 1, tp, [0 0 1], g, 1);  % beam away from the head
            tc.verifyTrue(isnan(out.gap_mm));
        end

        function label_zero_counts_as_water(tc)
            [m, g] = head(tc);
            m(m == 1) = 0;
            tp = tc.C + [0 0 tc.R + 5 + tc.EXIT];
            out = tp_head_clearance(m, 1, tp, [0 0 -1], g, 1);
            tc.verifyEqual(out.gap_mm, 5, 'AbsTol', 1);
        end

        function pipeline_check_errors_past_tolerance(tc)
            [m, ~, p, pl] = pipeline_case(tc, tc.C + [0 0 tc.R]);
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:transducerInHead');
            % the message names the shift and a corrected apex
            try
                evalc('check_transducer_head_clearance(p, m, pl)');
            catch err
                tc.verifySubstring(err.message, 'T1 voxel');
                tc.verifySubstring(err.message, 'focal_distance_ep');
            end
        end

        function pipeline_check_passes_within_tolerance(tc)
            for d = [5, 0, -0.5]                               % gap off the pole (mm)
                [m, ~, p, pl] = pipeline_case(tc, tc.C + [0 0 tc.R + d + tc.EXIT]);
                [~, gaps] = evalc('check_transducer_head_clearance(p, m, pl)');
                tc.verifyEqual(gaps, d, 'AbsTol', 1, sprintf('gap %g mm', d));
            end
        end

        function tolerance_key_decides(tc)
            [m, ~, p, pl] = pipeline_case(tc, tc.C + [0 0 tc.R + tc.EXIT - 3]);   % 3 mm overlap
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:transducerInHead');
            p.placement.max_head_overlap_mm = 4;
            [~, gaps] = evalc('check_transducer_head_clearance(p, m, pl)');
            tc.verifyEqual(gaps, -3, 'AbsTol', 1);
        end

        function skipped_runs(tc)
            [m, ~, p, pl] = pipeline_case(tc, tc.C);           % wholly inside
            q = p; q.simulation.medium = 'water';
            tc.verifyTrue(isnan(check_transducer_head_clearance(q, m, pl)));
            q = p; q.grid.axisymmetric = 1;
            tc.verifyTrue(isnan(check_transducer_head_clearance(q, m, pl)));
            tc.verifyTrue(isnan(check_transducer_head_clearance(p, struct(), pl)));
        end

        function matrix_array_uses_z_axis(tc)
            [m, ~, p, pl] = pipeline_case(tc, tc.C - [0 0 tc.R]);   % apex on the -z pole, beam +z
            p.transducer.type = 'matrix';
            p.transducer.matrix = struct('curv_radius_mm', 63.2, 'dist_geom_ep_mm', 52.64, 'outer_diameter_mm', 60.8);
            p.transducer.focus_pos = p.transducer.trans_pos + [20 0 1];  % steered focus: axis stays +z
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:transducerInHead');
        end

        function shift_action_warns_and_returns_overlap(tc)
            [m, ~, p, pl] = pipeline_case(tc, tc.C + [0 0 tc.R + tc.EXIT - 3]);   % 3 mm overlap
            p.placement.head_overlap_action = 'shift';
            tc.verifyWarning(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:transducerShifted');
            [~, ~, shifts] = evalc_warning_off(@() check_transducer_head_clearance(p, m, pl));
            tc.verifyEqual(shifts, 3, 'AbsTol', 1);
            % the Action argument overrides the config
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl, Action='error'), ...
                'PRESTUS:placement:transducerInHead');
        end

        function shifted_pose_passes_the_check(tc)
            % grid = T1 here (1 mm, identity): move back, then the check passes with gap ~0
            for ov = [3, 8, 12]
                [m, ~, p, pl] = pipeline_case(tc, tc.C + [0 0 tc.R + tc.EXIT - ov]);
                p.placement.head_overlap_action = 'shift';
                [~, ~, shifts] = evalc_warning_off(@() check_transducer_head_clearance(p, m, pl));
                q = shift_transducers_outward(p, shifts, pl.t1_header);
                tc.verifyEqual(q.state.head_clearance_shift_mm, shifts', 'AbsTol', 1e-12);
                tc.verifyEqual(norm(q.transducer.focus_pos - q.transducer.trans_pos), ...
                    norm(p.transducer.focus_pos - p.transducer.trans_pos), 'AbsTol', 1e-9);
                [~, gaps] = evalc('check_transducer_head_clearance(q, m, pl, Action=''error'')');
                tc.verifyEqual(gaps, 0, 'AbsTol', 1, sprintf('overlap %g mm', ov));
            end
        end

        function shift_action_negative_controls(tc)
            % no shift within the tolerance
            [m, ~, p, pl] = pipeline_case(tc, tc.C + [0 0 tc.R + tc.EXIT + 5]);
            p.placement.head_overlap_action = 'shift';
            [~, ~, shifts] = evalc_warning_off(@() check_transducer_head_clearance(p, m, pl));
            tc.verifyEqual(shifts, 0);
            % overlap above max_head_shift_mm still stops the run
            [m, ~, p, pl] = pipeline_case(tc, tc.C + [0 0 tc.R]);                % 10.6 mm overlap
            p.placement.head_overlap_action = 'shift';
            p.placement.max_head_shift_mm = 5;
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:transducerInHead');
            err = capture_error(@() check_transducer_head_clearance(p, m, pl));
            tc.verifySubstring(err.message, 'max_head_shift_mm');
            % saturated overlap (wholly inside) has no known shift
            [m, ~, p, pl] = pipeline_case(tc, tc.C);
            p.placement.head_overlap_action = 'shift';
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:transducerInHead');
            % matrix arrays are not moved
            [m, ~, p, pl] = pipeline_case(tc, tc.C - [0 0 tc.R]);
            p.placement.head_overlap_action = 'shift';
            p.transducer.type = 'matrix';
            p.transducer.matrix = struct('curv_radius_mm', 63.2, 'dist_geom_ep_mm', 52.64, 'outer_diameter_mm', 60.8);
            p.transducer.focus_pos = p.transducer.trans_pos + [20 0 1];
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:transducerInHead');
            % unknown action
            p.placement.head_overlap_action = 'move';
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:badOverlapAction');
        end

        function shift_uses_mm_with_anisotropic_voxels(tc)
            p = struct();
            p.transducer = struct('type', 'annular', 'annular', struct(), ...
                'trans_pos', [10 10 10], 'focus_pos', [10 10 60]);
            hdr = struct('PixelDimensions', [1 1 2]);                         % axis along z, 2 mm voxels
            q = shift_transducers_outward(p, 4, hdr);
            tc.verifyEqual(q.transducer.trans_pos, [10 10 8], 'AbsTol', 1e-12);   % 4 mm = 2 voxels
            tc.verifyEqual(q.transducer.focus_pos, [10 10 58], 'AbsTol', 1e-12);
            q = shift_transducers_outward(p, 0, hdr);                         % no shift: unchanged
            tc.verifyEqual(q.transducer.trans_pos, p.transducer.trans_pos);
        end
    end

    methods (Access = private)

        function [m, g] = head(tc)
            [x, y, z] = ndgrid(1:121, 1:121, 1:121);
            m = ones(121, 121, 121, 'uint8');
            m((x - tc.C(1)).^2 + (y - tc.C(2)).^2 + (z - tc.C(3)).^2 <= tc.R^2) = 2;
            g = struct('curv_radius_mm', 63.2, 'dist_geom_ep_mm', 52.64, 'elem_od_mm', [20 40 60.8]);
        end

        function [m, g, p, pl] = pipeline_case(tc, tp)
            [m, g] = head(tc);
            fp = tc.C;
            if isequal(tp, tc.C), fp = tc.C - [0 0 20]; end
            p = struct();
            p.simulation.medium = 'layered';
            p.grid = struct('resolution_mm', 1, 'axisymmetric', 0);
            p.medium_properties = struct('water', struct(), 'skin', struct());
            p.placement = struct('max_head_overlap_mm', 1, 'skin_gap_mm', 5, 'head_overlap_action', 'error');
            p.transducer = struct('type', 'annular', 'annular', g, 'trans_pos', tp, 'focus_pos', fp);
            p.state = struct('planned_trans_t1_vox', tp, 'planned_focus_t1_vox', fp);
            pl = struct('t1_header', struct('PixelDimensions', [1 1 1]));
        end
    end
end


function [txt, gaps, shifts] = evalc_warning_off(fn)
% Run fn with its log captured and the shift warning silenced
    s = warning('off', 'PRESTUS:placement:transducerShifted');
    restore = onCleanup(@() warning(s));
    gaps = []; shifts = [];
    txt = evalc('[gaps, shifts] = fn();');
end


function err = capture_error(fn)
    err = [];
    try
        fn();
    catch err
    end
end
