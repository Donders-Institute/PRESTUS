classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_crop_region < matlab.unittest.TestCase
% TEST_CROP_REGION  PREPROC_CROP_GRID head region: 'skin' keeps all tissue and,
% along the head axes, ends the box headmodel.brain_margin_mm beyond the grey
% matter and every focus and, when set (default: no cut), headmodel.
% skull_base_margin_mm below the lowest grey matter, with the bowls always kept; no cut without the axes, for
% segmentations without grey matter (with a warning), or with crop_region
% 'csf_expansion'.
% With grid.fft_sizing 'joint' the grid and grid + 2*PML (KWAVE_PML_SETTINGS)
% are both small-prime. Synthetic 48^3 head of 1 mm voxels with a "neck"
% column almost down to the volume edge; makeBowl (k-Wave) for the transducer.
%
%   results = runtests('tests/test_crop_region.m');

    methods (Test)

        function test_cut_below_lowest_grey_matter(tc)
            [p, masks, seg, bone, tp, fp] = crop_setup();
            [~, ~, ~, ~, p_none, tp_none] = preproc_crop_grid(p, masks, seg, bone, tp, fp);
            [m_cut, ~, ~, ~, p_cut, tp_cut] = preproc_crop_grid(p, masks, seg, bone, tp, fp, [], ...
                zeros(0,3), zeros(0,3), eye(3));
            % no cut: the neck starts at z = 3, so the box starts at z = 2 (1-voxel margin);
            % cut: lowest grey matter z = 24, margin 5 mm -> tissue from z = 19, box from z = 18
            tc.verifyEqual(tp_none(3) - tp_cut(3), 16);
            tc.verifyEqual(p_none.grid.dims(3) - p_cut.grid.dims(3), 16);
            tc.verifyEqual(p_cut.grid.dims(1:2), p_none.grid.dims(1:2));
            % the tissue inside the box is kept: neck voxels of z >= 18 are still skin
            i_skin = find(strcmp(fieldnames(p.medium_properties), 'skin'));
            tc.verifyEqual(nnz(m_cut == i_skin), nnz(masks(:, :, 18:end) == i_skin));
        end

        function test_default_has_no_skull_base_cut(tc)
            % the default leaves the neck in the grid; the explicit 5 mm cut of
            % crop_setup is the positive control (test_cut_below_lowest_grey_matter)
            d = load_parameters();
            tc.verifyEmpty(d.headmodel.skull_base_margin_mm);
            [p, masks, seg, bone, tp, fp] = crop_setup();
            p.headmodel.skull_base_margin_mm = d.headmodel.skull_base_margin_mm;
            [~, ~, ~, ~, p_none, tp_none] = preproc_crop_grid(p, masks, seg, bone, tp, fp);
            [~, ~, ~, ~, p_def, tp_def] = preproc_crop_grid(p, masks, seg, bone, tp, fp, [], ...
                zeros(0,3), zeros(0,3), eye(3));
            tc.verifyEqual(p_def.grid.dims, p_none.grid.dims);
            tc.verifyEqual(tp_def, tp_none);
        end

        function test_cut_moves_below_a_low_focus(tc)
            [p, masks, seg, bone, tp, fp] = crop_setup();
            fp_low = [24 24 15];
            [~, ~, ~, ~, p_none, tp_none] = preproc_crop_grid(p, masks, seg, bone, tp, fp_low);
            [~, ~, ~, ~, ~, tp_cut, fp_cut] = preproc_crop_grid(p, masks, seg, bone, tp, fp_low, [], ...
                zeros(0,3), zeros(0,3), eye(3));
            % focus z = 15 -> tissue from z = 10, box from z = 9 (no cut: from z = 2)
            tc.verifyEqual(tp_none(3) - tp_cut(3), 7);
            tc.verifyEqual(fp_cut(3), 15 - 9 + 1);
            tc.verifyGreaterThan(p_none.grid.dims(3), 0);
        end

        function test_direction_is_honoured(tc)
            % the same head upside down with the superior axis -z gives the same box
            [p, masks, seg, bone, tp, fp] = crop_setup();
            n = size(seg, 3);
            [~, ~, ~, ~, p_up] = preproc_crop_grid(p, masks, seg, bone, tp, fp, [], zeros(0,3), zeros(0,3), eye(3));
            flipz = @(v) flip(v, 3);
            tp_f = [tp(1:2), n + 1 - tp(3)]; fp_f = [fp(1:2), n + 1 - fp(3)];
            [~, ~, ~, ~, p_dn] = preproc_crop_grid(p, flipz(masks), flipz(seg), flipz(bone), tp_f, fp_f, [], ...
                zeros(0,3), zeros(0,3), diag([1 1 -1]));
            tc.verifyEqual(p_dn.grid.dims, p_up.grid.dims);
            % negative control: the wrong direction cuts the top of the head instead
            [~, ~, ~, ~, p_wrong] = preproc_crop_grid(p, flipz(masks), flipz(seg), flipz(bone), tp_f, fp_f, [], ...
                zeros(0,3), zeros(0,3), eye(3));
            tc.verifyNotEqual(p_wrong.grid.dims, p_up.grid.dims);
        end

        function test_no_cut_cases(tc)
            [p, masks, seg, bone, tp, fp] = crop_setup();
            [~, ~, ~, ~, p_none] = preproc_crop_grid(p, masks, seg, bone, tp, fp);
            up = {[], zeros(0,3), zeros(0,3), eye(3)};
            % margins empty: no cut
            q = p; q.headmodel.skull_base_margin_mm = []; q.headmodel.brain_margin_mm = [];
            [~, ~, ~, ~, p_q] = preproc_crop_grid(q, masks, seg, bone, tp, fp, up{:});
            tc.verifyEqual(p_q.grid.dims, p_none.grid.dims);
            % no grey matter (phantom): no cut
            seg_nogm = seg; seg_nogm(seg == getidx(charm_seg_labels(), 'gm')) = getidx(charm_seg_labels(), 'wm');
            p_ph = tc.verifyWarning(@() crop_params(p, masks, seg_nogm, bone, tp, fp, up), ...
                'PRESTUS:crop:noGreyMatter');
            tc.verifyEqual(p_ph.grid.dims, p_none.grid.dims);
            % no warning when the cuts are switched off or grey matter is present
            q = p; q.headmodel.skull_base_margin_mm = []; q.headmodel.brain_margin_mm = [];
            tc.verifyWarningFree(@() crop_params(q, masks, seg_nogm, bone, tp, fp, up));
            tc.verifyWarningFree(@() crop_params(p, masks, seg, bone, tp, fp, up));
            % crop_region csf_expansion: the direction is ignored
            q = p; q.headmodel.crop_region = 'csf_expansion';
            [~, ~, ~, ~, p_c1] = preproc_crop_grid(q, masks, seg, bone, tp, fp);
            [~, ~, ~, ~, p_c2] = preproc_crop_grid(q, masks, seg, bone, tp, fp, up{:});
            tc.verifyEqual(p_c2.grid.dims, p_c1.grid.dims);
            % ... and it sets the neck far from the CSF to water (negative control for 'skin')
            tc.verifyLessThan(p_c1.grid.dims(3), p_none.grid.dims(3));
        end

        function test_face_cut_keeps_bowl(tc)
            % a "nose" of skin 20 mm in front (+y) of the grey matter; brain margin 5 mm
            [p, masks, seg, bone, tp, fp] = crop_setup();
            i_skin = find(strcmp(fieldnames(p.medium_properties), 'skin'));
            seg(22:26, 29:46, 28:32) = getidx(charm_seg_labels(), 'skin');
            masks(seg == getidx(charm_seg_labels(), 'skin')) = i_skin;
            p.headmodel.brain_margin_mm = 5;
            ax = {[], zeros(0,3), zeros(0,3), eye(3)};
            [~, ~, ~, ~, p_cut, tp_cut] = preproc_crop_grid(p, masks, seg, bone, tp, fp, ax{:});
            q = p; q.headmodel.brain_margin_mm = [];
            [~, ~, ~, ~, p_none, tp_none] = preproc_crop_grid(q, masks, seg, bone, tp, fp, ax{:});
            % +y: grey matter ends at y = 28, plane at 33, box to 34 (1-voxel margin); without: nose to 46 -> 47
            tc.verifyEqual(p_none.grid.dims(2) - p_cut.grid.dims(2), 13);
            % the bowl on -x (x = 8) lies beyond the -x plane (20 - 5 = 15) and is kept
            tc.verifyEqual(tp_cut(1), tp_none(1));
            tc.verifyEqual(p_cut.grid.dims(1), p_none.grid.dims(1));
            % the scalp on top (z 39..40) is within 5 mm of the grey matter (z 36): z unchanged
            tc.verifyEqual(p_cut.grid.dims(3), p_none.grid.dims(3));
        end

        function test_source_margin_around_bowl(tc)
            % transducer on -x aimed along +x: its apex (x = 8) bounds the box. kWaveArray
            % sources keep 8 voxels behind the apex (box from x = 0), point sources the
            % 1-voxel margin (box from x = 7); the other faces are set by the head
            [p, masks, seg, bone, tp, fp] = crop_setup();
            ax = {[], zeros(0,3), zeros(0,3), eye(3)};
            p.grid.use_kWaveArray = 1;
            [~, ~, ~, ~, p_on, tp_on] = preproc_crop_grid(p, masks, seg, bone, tp, fp, ax{:});
            p.grid.use_kWaveArray = 0;
            [~, ~, ~, ~, p_off, tp_off] = preproc_crop_grid(p, masks, seg, bone, tp, fp, ax{:});
            tc.verifyEqual(tp_on(1) - tp_off(1), 7);
            tc.verifyEqual(p_on.grid.dims - p_off.grid.dims, [7 0 0]);
            % the box start below index 1 is padded, not clipped: the apex sits 8 voxels in
            tc.verifyEqual(tp_on(1), 9);
        end

        function test_bowl_leaving_volume_is_kept_whole(tc)
            % a 30 mm bowl at the -y face, aimed along +x: its rim reaches y = -12,
            % beyond what the source spread padding (4 voxels) covers. The grid
            % must hold every bowl voxel (kWaveArray drops points outside it);
            % padding for the bowl centre alone lost 8 rows of the rim
            [p, masks, seg, bone] = crop_setup();
            p.transducer.annular.elem_od_mm = 30;
            p.transducer.annular.curv_radius_mm = 40;
            p.grid.use_kWaveArray = 1;
            tp = [3 3 30]; fp = [43 3 30];
            ax = {[], zeros(0,3), zeros(0,3), eye(3)};
            warning('off', 'all'); c = onCleanup(@() warning('on', 'all'));
            [~, ~, ~, ~, p_out, tp_out, fp_out] = preproc_crop_grid(p, masks, seg, bone, tp, fp, ax{:});
            clear c
            n_grid = nnz(transducer_setup(p.transducer, tp_out, fp_out, p_out.grid.dims, 1, p));
            off = [40 40 0];
            n_full = nnz(transducer_setup(p.transducer, tp + off, fp + off, [100 100 60], 1, p));
            tc.verifyEqual(n_grid, n_full);
            tc.verifyGreaterThan(n_full, 0);
        end

        function test_transducer_extent_beyond_volume(tc)
            % extent in the frame of trans_pos: negative where the bowl leaves the volume
            [p] = crop_setup();
            p.transducer.annular.elem_od_mm = 30;
            p.transducer.annular.curv_radius_mm = 40;
            [lo, hi] = transducer_grid_extent(p.transducer, [3 3 30], [43 3 30], 1, p);
            tc.verifyLessThanOrEqual(lo(2), -11);      % rim radius 15 mm around y = 3
            tc.verifyGreaterThanOrEqual(hi(2), 17);
            tc.verifyGreaterThanOrEqual(lo(1), 2);     % the bowl lies in front of its apex (+x)
            tc.verifyLessThanOrEqual(hi(1), 3 + 4);    % sag of a 15 mm radius on 40 mm: ~3 mm
        end

        function test_bowl_inside_volume_needs_no_padding(tc)
            % negative control: the fixture's bowl lies inside the volume; no
            % warning and the grid of test_source_margin_around_bowl
            [p, masks, seg, bone, tp, fp] = crop_setup();
            ax = {[], zeros(0,3), zeros(0,3), eye(3)};
            p.grid.use_kWaveArray = 1;
            tc.verifyWarningFree(@() preproc_crop_grid(p, masks, seg, bone, tp, fp, ax{:}));
            [~, ~, ~, ~, ~, tp_on] = preproc_crop_grid(p, masks, seg, bone, tp, fp, ax{:});
            tc.verifyEqual(tp_on(1), 9);
        end

        function test_rotated_axes_match_rotated_head(tc)
            % the head turned 90 degrees about z with the axes turned alike gives the same box size
            [p, masks, seg, bone, tp, fp] = crop_setup();
            p.headmodel.brain_margin_mm = 5;
            ax = {[], zeros(0,3), zeros(0,3), eye(3)};
            [~, ~, ~, ~, p_a] = preproc_crop_grid(p, masks, seg, bone, tp, fp, ax{:});
            n = size(seg, 1);
            rot = @(v) permute(flip(v, 1), [2 1 3]);                % new(y, n+1-x) = old(x, y)
            rp = @(q) [q(2), n + 1 - q(1), q(3)];
            R = [0 -1 0; 1 0 0; 0 0 1];                              % rows: old R, A, S axes in new voxels
            [~, ~, ~, ~, p_b] = preproc_crop_grid(p, rot(masks), rot(seg), rot(bone), rp(tp), rp(fp), ...
                [], zeros(0,3), zeros(0,3), R);
            tc.verifyEqual(p_b.grid.dims([2 1 3]), p_a.grid.dims);
        end

        function test_joint_sizing_matches_pml(tc)
            [p, masks, seg, bone, tp, fp] = crop_setup();
            p.grid.max_expand = 40;
            for sizing = {'joint', 'separate'}
                p.grid.fft_sizing = sizing{1};
                [~, ~, ~, ~, p_out] = preproc_crop_grid(p, masks, seg, bone, tp, fp, [], ...
                    zeros(0,3), zeros(0,3), eye(3));
                d = p_out.grid.dims;
                kgrid = kWaveGrid(d(1), 1e-3, d(2), 1e-3, d(3), 1e-3);
                pml = kwave_pml_settings(p_out, kgrid);
                total.(sizing{1}) = d + 2*pml;
                if strcmp(sizing{1}, 'joint')
                    tc.verifyLessThanOrEqual(arrayfun(@(t) max(factor(t)), d), [7 7 7]);
                    tc.verifyLessThanOrEqual(arrayfun(@(t) max(factor(t)), d + 2*pml), [7 7 7]);
                end
            end
            tc.verifyLessThanOrEqual(prod(total.joint), prod(total.separate));
        end

    end
end

function p_out = crop_params(p, masks, seg, bone, tp, fp, up)
% The parameters PREPROC_CROP_GRID returns (its fifth output)
    [~, ~, ~, ~, p_out] = preproc_crop_grid(p, masks, seg, bone, tp, fp, up{:});
end

function [p, masks, seg, bone, tp, fp] = crop_setup()
% 48^3 voxels of 1 mm: CSF around a grey-matter block (z 24..36), brain
% inside, skin over the top, and a skin "neck" column from z = 3 up to the
% head; transducer on -x. No FFT enlargement, so crop bounds are compared raw.
    p = load_parameters();
    p.grid.resolution_mm      = 1;
    p.grid.max_expand         = 0;
    p.headmodel.head_pad_mm   = 0;
    p.headmodel.csf_expansion = 10;
    p.headmodel.crop_region   = 'skin';
    p.headmodel.skull_base_margin_mm = 5;
    p.headmodel.brain_margin_mm      = 25;      % beyond the 48-voxel volume: no cut unless a test sets it
    p.transducer = struct('type', 'annular', 'annular', struct('elem_n', 1, ...
        'elem_od_mm', 9, 'elem_id_mm', 0, 'curv_radius_mm', 12));
    names   = fieldnames(p.medium_properties);
    i_water = find(strcmp(names, 'water'));
    i_brain = find(strcmp(names, 'brain'));
    i_skin  = find(strcmp(names, 'skin'));
    L = charm_seg_labels();
    n = 48;
    seg = zeros(n, n, n);
    seg(16:32, 16:32, 22:38) = getidx(L, 'csf');
    seg(20:28, 20:28, 24:36) = getidx(L, 'gm');
    seg(20:28, 20:28, 3:21)  = getidx(L, 'skin');      % neck
    seg(16:32, 16:32, 39:40) = getidx(L, 'skin');      % scalp on top
    masks = repmat(single(i_water), n, n, n);
    masks(seg == getidx(L, 'gm'))   = i_brain;
    masks(seg == getidx(L, 'skin')) = i_skin;
    bone = zeros(n, n, n);
    tp = [8 24 30];
    fp = [24 24 30];
end
