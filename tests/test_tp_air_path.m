classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_tp_air_path < matlab.unittest.TestCase
% TEST_TP_AIR_PATH  Internal air on the beam path of heuristic candidates (TP_AIR_PATH).
%
% A spherical head (1 mm voxels) with a block of charm Air-Internal (label 501)
% between the scalp and the centre on the +x side. The candidate entering on +x
% has air across whole beam cross-sections; the one entering on -x has none.
% Sources without a mask before the head model, a missing labelling, and a
% labelling on another grid give NaN columns.
%
%   results = runtests('tests/test_tp_air_path.m');

    methods (Test)

        function air_side_is_detected(tc)
            [tpos, img, hdr, p, m2m] = setup_case(tc);
            [~, out] = evalc('tp_air_path(tpos, img, hdr, p, m2m, 1)');
            tc.verifyGreaterThan(out.air_frac_max(1), 0.9, '+x path crosses the air block');
            tc.verifyGreaterThan(out.air_frac_vol(1), 0);
            tc.verifyEqual(out.air_frac_max(2), 0, '-x path has no air (negative control)');
            tc.verifyEqual(out.air_frac_vol(2), 0);
        end

        function segmentation_labels_source(tc)
            [tpos, img, hdr, p, m2m] = setup_case(tc);
            img2 = img;
            img2(55:62, 33:47, 33:47) = 9;                 % air labelled in the segmentation itself
            p.headmodel.air_cavities = struct('source', 'segmentation', 'labels', 9);
            [~, out] = evalc('tp_air_path(tpos, img2, hdr, p, m2m, 1)');
            tc.verifyGreaterThan(out.air_frac_max(1), 0.9);
            tc.verifyEqual(out.air_frac_max(2), 0);
        end

        function unavailable_mask_gives_nan(tc)
            [tpos, img, hdr, p, m2m] = setup_case(tc);
            for src = {'none', 'hu'}
                q = p;
                q.headmodel.air_cavities.source = src{1};
                [~, out] = evalc('tp_air_path(tpos, img, hdr, q, m2m, 1)');
                tc.verifyTrue(all(isnan(out.air_frac_max)), src{1});
            end
            % labelling on another grid
            lab = fullfile(m2m, 'segmentation', 'labeling.nii.gz');
            delete(lab);
            niftiwrite(zeros(40, 40, 40, 'uint16'), fullfile(m2m, 'segmentation', 'labeling.nii'), 'Compressed', true);
            [~, out] = evalc('tp_air_path(tpos, img, hdr, p, m2m, 1)');
            tc.verifyTrue(all(isnan(out.air_frac_max)), 'grid mismatch');
            % no labelling at all
            delete(lab);
            [~, out] = evalc('tp_air_path(tpos, img, hdr, p, m2m, 1)');
            tc.verifyTrue(all(isnan(out.air_frac_max)), 'missing labelling');
        end

    end

end

function [tpos, img, hdr, p, m2m] = setup_case(tc)
    root = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
    m2m = fullfile(root, 'm2m_sub-001');
    mkdir(fullfile(m2m, 'segmentation'));
    n = 80; c = 40;
    [x, y, z] = ndgrid(1:n, 1:n, 1:n);
    img = uint8(sqrt((x - c).^2 + (y - c).^2 + (z - c).^2) <= 30) * 5;
    niftiwrite(img, fullfile(m2m, 'final_tissues.nii'), 'Compressed', true);
    hdr = niftiinfo(fullfile(m2m, 'final_tissues.nii.gz'));
    img = niftiread(fullfile(m2m, 'final_tissues.nii.gz'));
    lab = zeros(n, n, n, 'uint16');
    lab(img > 0) = 5;
    lab(55:62, 33:47, 33:47) = 501;                     % air between the +x scalp and the centre
    niftiwrite(lab, fullfile(m2m, 'segmentation', 'labeling.nii'), 'Compressed', true);

    scalp = [70 40 40; 10 40 40];                       % +x and -x entry points on the sphere
    idx = sub2ind([n n n], scalp(:, 1), scalp(:, 2), scalp(:, 3));
    tpos = table(idx, scalp(:, 1), scalp(:, 2), scalp(:, 3), [c; c], [c; c], [c; c], ...
        'VariableNames', {'idx', 'trans_x', 'trans_y', 'trans_z', 'targ_x', 'targ_y', 'targ_z'});

    p = struct();
    p.transducer = struct('type', 'annular', 'annular', struct('curv_radius_mm', 60, ...
        'elem_od_mm', 20, 'dist_geom_ep_mm', []));
    p.placement.skin_gap_mm = 5;
    p.headmodel.air_cavities = struct('source', 'simnibs', 'simnibs_labels', 501);
    w = warning('off', 'all');
    tc.addTeardown(@() warning(w));
end
