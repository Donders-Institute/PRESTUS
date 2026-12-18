classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_resolve_target_focal_distance < matlab.unittest.TestCase
% TEST_RESOLVE_TARGET_FOCAL_DISTANCE  Focal depth setting of target-based placement
%
% resolve_target_focal_distance (PlanTUS, TUS_entry): an empty
% focal_distance_ep is the exit-plane-to-target distance along the beam axis;
% a set one is kept and checked against it (warning beyond 5 mm); a bowl
% distance is converted with the apex-to-exit-plane depth. The end-to-end
% PlanTUS path is in test_plantus_placement (integration tier).
%
%   Run with:   results = runtests('tests/test_resolve_target_focal_distance.m');

    methods (Test)

        function test_empty_setting_is_the_target_depth(tc)
            % Target 3 mm off an axis along +z, 60 mm deep from the exit plane
            tr = annular_tr([], []);
            [ep, info] = quiet(@() resolve_target_focal_distance(tr, [0 0 0], [0 0 2], [3 0 60], 'Test'));
            tc.verifyEqual(ep, 60, 'AbsTol', 1e-12);
            tc.verifyEqual(info.lateral_mm, 3, 'AbsTol', 1e-12);
            tc.verifyTrue(info.derived);
        end

        function test_apex_origin_adds_the_bowl_depth(tc)
            % Apex at z = 0; bowl depth 63.2 - 52.38 = 10.82 mm; target 70 mm
            % from the apex -> 59.18 mm from the exit plane
            tr = annular_tr([], []);
            ep = quiet(@() resolve_target_focal_distance(tr, [0 0 0], [0 0 1], [0 0 70], 'Test', ...
                'Origin', 'apex'));
            tc.verifyEqual(ep, 70 - 10.82, 'AbsTol', 1e-9);
        end

        function test_set_value_is_kept_and_checked(tc)
            tr = annular_tr(57, []);
            % 3 mm short of the 60 mm target: within the tolerance, no warning
            ep = tc.verifyWarningFree(@() resolve_target_focal_distance(tr, [0 0 0], [0 0 1], [0 0 60], 'Test'));
            tc.verifyEqual(ep, 57);
            % 50 vs 60 mm: kept, warned with the derived value
            tr = annular_tr(50, []);
            ep = tc.verifyWarning(@() resolve_target_focal_distance(tr, [0 0 0], [0 0 1], [0 0 60], 'Test'), ...
                'PRESTUS:placement:focusOffTarget');
            tc.verifyEqual(ep, 50);
            msg = evalc('resolve_target_focal_distance(tr, [0 0 0], [0 0 1], [0 0 60], ''Test'');');
            msg = regexprep(msg, '\s+', ' ');   % the warning display wraps lines at the console width
            tc.verifySubstring(msg, 'short of');
            tc.verifySubstring(msg, 'focal_distance_ep: 60.0');
        end

        function test_bowl_setting_is_converted(tc)
            % focal_distance_bowl 70.82 -> 60 mm from the exit plane: on target
            tr = annular_tr([], 70.82);
            ep = tc.verifyWarningFree(@() resolve_target_focal_distance(tr, [0 0 0], [0 0 1], [0 0 60], 'Test'));
            tc.verifyEqual(ep, 60, 'AbsTol', 1e-9);
        end

        function test_target_behind_the_exit_plane_errors(tc)
            % Negative control for the derivation: no positive depth reaches it
            tr = annular_tr([], []);
            tc.verifyError(@() resolve_target_focal_distance(tr, [0 0 0], [0 0 1], [0 0 -5], 'Test'), ...
                'PRESTUS:placement:targetBehindExitPlane');
            tc.verifyError(@() resolve_target_focal_distance(tr, [0 0 0], [0 0 0], [0 0 5], 'Test'), ...
                'PRESTUS:placement:noBeamAxis');
        end

    end
end

function tr = annular_tr(ep, bowl)
    tr = struct('type', 'annular', 'focal_distance_ep', ep, 'focal_distance_bowl', bowl);
    tr.annular = struct('curv_radius_mm', 63.2, 'dist_geom_ep_mm', 52.38);
end

function varargout = quiet(f)
% Call f without printing its derivation line.
    [~, varargout{1:nargout}] = evalc('f()');
end
