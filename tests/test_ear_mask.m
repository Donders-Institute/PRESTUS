classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_ear_mask < matlab.unittest.TestCase
% TEST_EAR_MASK  Outer-ear detection (EAR_MASK, EAR_POINTS_GRID) and its use in
% CHECK_TRANSDUCER_HEAD_CLEARANCE and the heuristic placement (TP_EAR_CANDIDATES).
%
% A spherical head (1 mm voxels): brain to 50 mm, CSF labelled water to
% 52 mm, skull to 57 mm, skin to 62 mm. An ear-like fin of skin (4 mm thick,
% 25 mm tall) stands 16 mm out of the scalp on +x; a broad bump (radius
% 14 mm) sits on -x; an enclosed air pocket (radius 6 mm, like mastoid air
% cells) lies under the scalp beside the fin base. The fin is found and the
% scalp kept; the bump is kept; without the CSF or the enclosed-water rule
% the opening strips scalp into the ear mask (negative controls). In the
% pipeline check, a transducer whose exit plane lies 3 mm off the scalp over
% the fin fails with the whole head and passes with the ear left out. In the
% heuristic placement (charm labels), a candidate on the fin is dropped and
% one on +y kept; negative controls: avoid_in_heuristic 0 keeps both, and
% without fiducials nothing is dropped.
%
%   results = runtests('tests/test_ear_mask.m');

    properties (Constant)
        C = [76 76 76];        % head centre (voxels)
        SCALP = 62;            % outer skin radius (mm = voxels)
        EXIT = 63.2 - 52.64;   % CTX-500-like bowl: apex to exit plane (mm)
    end

    methods (Test)
        function fin_is_found_scalp_is_kept(tc)
            [m, fin, scalp] = tc.head();
            [mask, info] = ear_mask(m, tc.labels(), tc.C + [tc.SCALP + 4 0 0], 1);
            tc.verifyGreaterThan(nnz(mask & fin) / nnz(fin), 0.8);
            tc.verifyLessThan(nnz(mask & scalp) / nnz(scalp), 0.01);
            tc.verifyEqual(info.volume_ml, nnz(mask) / 1000, 'AbsTol', 1e-12);
            tc.verifyFalse(info.skipped);
        end

        function broad_bump_is_kept(tc)
            [m, ~, ~, bump] = tc.head();
            mask = ear_mask(m, tc.labels(), tc.C - [tc.SCALP + 4 0 0], 1);
            tc.verifyLessThan(nnz(mask & bump) / nnz(bump), 0.1);
        end

        function without_csf_rule_the_scalp_goes(tc)
            % negative control: CSF labelled water leaves scalp + skull a 10 mm shell;
            % a water channel near the ear joins the CSF to the outside water (as
            % gaps in a segmented skull do), so only the CSF rule keeps it
            [m, ~, scalp] = tc.head();
            m(tc.C(1) + (40:70), tc.C(2) + 25, tc.C(3)) = 1;   % CSF -> skull -> scalp -> outside
            P = tc.C + [tc.SCALP + 4 0 0];
            near = tc.near(P, 40) & scalp;
            mask = ear_mask(m, tc.labels(), P, 1);
            tc.verifyLessThan(nnz(mask & near) / nnz(near), 0.01);
            mask = ear_mask(m, tc.labels(), P, 1, 'CsfAsHead', false);
            tc.verifyGreaterThan(nnz(mask & near) / nnz(near), 0.2);
        end

        function enclosed_air_counts_as_head(tc)
            % an air pocket in the skull under the ear: scalp over it is kept;
            % negative control: without the enclosed-water rule it is stripped
            [m, fin] = tc.head();
            P = tc.C + [tc.SCALP + 4 0 0];
            over = tc.near(tc.C + [60 9 0], 8) & m == 3 & ~fin;  % scalp over the pocket
            mask = ear_mask(m, tc.labels(), P, 1);
            tc.verifyLessThan(nnz(mask & over) / nnz(over), 0.05);
            mask = ear_mask(m, tc.labels(), P, 1, 'EnclosedAsHead', false);
            tc.verifyGreaterThan(nnz(mask & over) / nnz(over), 0.2);
        end

        function far_point_is_skipped(tc)
            m = tc.head();
            [mask, info] = ear_mask(m, tc.labels(), [1e4 1e4 1e4], 1);
            tc.verifyFalse(any(mask(:)));
            tc.verifyTrue(info.skipped);
        end

        function ear_points_from_fiducials(tc)
            % identity transforms: RAS = 0-based voxel; LPA/RPA moved 15 mm posterior
            [p, pl] = tc.pipeline_case(tc.C + [tc.SCALP + 4 0 0]);
            pts = ear_points_grid(p, pl, 15);
            tc.verifyEqual(pts, [tc.C - [tc.SCALP + 4 0 0]; tc.C + [tc.SCALP + 4 0 0]], 'AbsTol', 1e-9);
            q = p; q.path.seg = tempname;                       % no SimNIBS folder
            [pts, note] = ear_points_grid(q, pl);
            tc.verifyEmpty(pts);
            tc.verifySubstring(note, 'Fiducials.csv');
        end

        function clearance_check_leaves_the_ear_out(tc)
            m = tc.head();
            [p, pl] = tc.pipeline_case(tc.C + [tc.SCALP + 4 0 0]);
            p.placement.ears = struct('ignore_in_clearance', 0);
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:transducerInHead');
            p.placement.ears.ignore_in_clearance = 1;
            [txt, gaps] = evalc('check_transducer_head_clearance(p, m, pl)');
            tc.verifyEqual(gaps, 3, 'AbsTol', 1);
            tc.verifySubstring(txt, 'without the outer ear');
        end

        function clearance_check_without_fiducials_still_fails(tc)
            % negative control: no ear point, no exclusion, and the log says so
            m = tc.head();
            [p, pl] = tc.pipeline_case(tc.C + [tc.SCALP + 4 0 0]);
            p.path.seg = tempname;
            tc.verifyError(@() check_transducer_head_clearance(p, m, pl), ...
                'PRESTUS:placement:transducerInHead');
            txt = evalc('try, check_transducer_head_clearance(p, m, pl); catch, end');
            tc.verifySubstring(txt, 'Outer ear not left out');
        end

        function heuristic_drops_candidate_over_the_ear(tc)
            [img, hdr, p, m2m, tpos] = tc.heuristic_case();
            [out, ear] = evalc_out(@() tp_ear_candidates(tpos, img, hdr, p, m2m, 1));
            tc.verifyTrue(any(ear(:)));
            tc.verifyEqual(height(out), 1);
            tc.verifyEqual(out.idx, tpos.idx(2));                 % the +y candidate stays
            tc.verifyEqual(out.ear_ml, 0);
        end

        function heuristic_keeps_all_when_switched_off(tc)
            % negative control: the ear is measured but nothing is dropped
            [img, hdr, p, m2m, tpos] = tc.heuristic_case();
            p.placement.ears.avoid_in_heuristic = 0;
            out = evalc_out(@() tp_ear_candidates(tpos, img, hdr, p, m2m, 1));
            tc.verifyEqual(height(out), 2);
            tc.verifyGreaterThan(out.ear_ml(1), 0);
            tc.verifyEqual(out.ear_ml(2), 0);
        end

        function heuristic_all_over_the_ear_errors(tc)
            [img, hdr, p, m2m, tpos] = tc.heuristic_case();
            tc.verifyError(@() evalc_out(@() tp_ear_candidates(tpos(1, :), img, hdr, p, m2m, 1)), ...
                'PRESTUS:placement:allCandidatesOnEar');
        end

        function heuristic_without_fiducials_drops_nothing(tc)
            % negative control: no ear points, ear_ml NaN, every candidate kept
            [img, hdr, p, ~, tpos] = tc.heuristic_case();
            out = evalc_out(@() tp_ear_candidates(tpos, img, hdr, p, tempname, 1));
            tc.verifyEqual(height(out), 2);
            tc.verifyTrue(all(isnan(out.ear_ml)));
        end
    end

    methods (Access = private)
        function [img, hdr, p, m2m, tpos] = heuristic_case(tc)
            % charm labels: 0 background, 1 white matter, 3 CSF, 7 bone, 5 scalp
            m = tc.head();
            img = zeros(size(m), 'uint8');
            img(m == 2) = 1; img(m == 4) = 7; img(m == 3) = 5;
            [x, y, z] = ndgrid(1:size(m, 1), 1:size(m, 2), 1:size(m, 3));
            r = sqrt((x - tc.C(1)).^2 + (y - tc.C(2)).^2 + (z - tc.C(3)).^2);
            img(m == 1 & r <= 52) = 3;                         % CSF is tissue in charm
            hdr = struct('Transform', struct('T', eye(4)), 'PixelDimensions', [1 1 1], 'ImageSize', size(img));
            [p, pl] = tc.pipeline_case(tc.C + [tc.SCALP + 4 0 0]);   % writes the fiducials
            m2m = fullfile(p.path.seg, 'm2m_sub-001');
            assert(isstruct(pl));
            p.placement.ears = struct('avoid_in_heuristic', 1);
            p.transducer = p.transducer(1);
            scalp = [tc.C + [tc.SCALP 0 0]; tc.C + [0 tc.SCALP 0]];   % on the fin's base; on +y
            idx = sub2ind(size(img), scalp(:, 1), scalp(:, 2), scalp(:, 3));
            tpos = table(idx, repmat(tc.C(1), 2, 1), repmat(tc.C(2), 2, 1), repmat(tc.C(3), 2, 1), ...
                'VariableNames', {'idx', 'targ_x', 'targ_y', 'targ_z'});
        end

        function l = labels(~)
            l = struct('water', 1, 'brain', 2, 'skin', 3);
        end

        function b = near(tc, p, r)
            [x, y, z] = ndgrid(1:2 * tc.C(1) - 1, 1:2 * tc.C(2) - 1, 1:2 * tc.C(3) - 1);
            b = (x - p(1)).^2 + (y - p(2)).^2 + (z - p(3)).^2 <= r^2;
        end

        function [m, fin, scalp, bump] = head(tc)
            n = 2 * tc.C - 1;
            [x, y, z] = ndgrid(1:n(1), 1:n(2), 1:n(3));
            r = sqrt((x - tc.C(1)).^2 + (y - tc.C(2)).^2 + (z - tc.C(3)).^2);
            m = ones(n, 'uint8');                              % water
            m(r <= tc.SCALP) = 3;                              % skin
            m(r <= 57) = 4;                                    % skull
            m(r <= 52) = 1;                                    % CSF, labelled water
            m(r <= 50) = 2;                                    % brain
            scalp = m == 3;
            fin = abs(y - tc.C(2)) <= 2 & abs(z - tc.C(3)) <= 12 & ...
                x - tc.C(1) > tc.SCALP & x - tc.C(1) <= tc.SCALP + 16;
            rb = sqrt((x - tc.C(1) + tc.SCALP).^2 + (y - tc.C(2)).^2 + (z - tc.C(3)).^2);
            bump = rb <= 14 & r > tc.SCALP;
            m(fin | bump) = 3;
            rp = sqrt((x - tc.C(1) - 54).^2 + (y - tc.C(2) - 9).^2 + (z - tc.C(3)).^2);
            m(rp <= 6) = 1;                                    % enclosed air pocket, 1.3 mm under the surface
        end

        function [p, pl] = pipeline_case(tc, ear_vox)
            % transducer on +x, exit plane 3 mm off the scalp, i.e. 13 mm inside the fin
            g = struct('curv_radius_mm', 63.2, 'dist_geom_ep_mm', 52.64, 'elem_od_mm', [20 40 60.8]);
            tp = tc.C + [tc.SCALP + 3 + tc.EXIT 0 0];
            p = struct();
            p.subject_id = 1;
            p.simulation.medium = 'layered';
            p.grid = struct('resolution_mm', 1, 'axisymmetric', 0);
            p.medium_properties = struct('water', struct(), 'brain', struct(), 'skin', struct(), 'skull', struct());
            p.placement = struct('max_head_overlap_mm', 1, 'skin_gap_mm', 5, 'head_overlap_action', 'error');
            p.transducer = struct('type', 'annular', 'annular', g, 'trans_pos', tp, 'focus_pos', tc.C);
            p.state = struct('planned_trans_t1_vox', tp, 'planned_focus_t1_vox', tc.C);
            % SimNIBS folder with fiducials; identity T1 header and T1-to-grid transform
            seg = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            d = fullfile(seg, 'm2m_sub-001', 'eeg_positions');
            mkdir(d);
            other = 2 * tc.C - ear_vox;                        % mirror point for the other ear
            fid = fopen(fullfile(d, 'Fiducials.csv'), 'w');
            fprintf(fid, 'Fiducial,%g,%g,%g,Nz\n', tc.C - 1 + [0 70 0]);
            fprintf(fid, 'Fiducial,%g,%g,%g,Iz\n', tc.C - 1 - [0 70 0]);
            fprintf(fid, 'Fiducial,%g,%g,%g,LPA\n', other - 1 + [0 15 0]);
            fprintf(fid, 'Fiducial,%g,%g,%g,RPA\n', ear_vox - 1 + [0 15 0]);
            fclose(fid);
            p.path.seg = seg;
            pl = struct('t1_header', struct('PixelDimensions', [1 1 1], 'Transform', struct('T', eye(4))), ...
                'transf', eye(4));
        end
    end
end


function varargout = evalc_out(f) %#ok<INUSD> (used inside evalc)
% Run f quietly and return its outputs
    varargout = cell(1, max(nargout, 1));
    [~, varargout{:}] = evalc('f()');
end
