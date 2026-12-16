classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_localite_planning_export < matlab.unittest.TestCase
% TEST_LOCALITE_PLANNING_EXPORT  Localite planning T1 and positions for every placement mode.
%
% EXPORT_LOCALITE_PLANNING runs after placement whatever placement.mode set
% the positions, so these tests use positions as any mode leaves them
% (1-based T1 voxels, one or two transducers) on a synthetic T1 stored LAS
% with a shifted origin. They check that each exported coordinate points at
% the same anatomy in the planning image as the T1 voxel it came from, the
% switch and its warnings, a T1 on another grid (negative control), keeping
% an existing image, the rename of the v0.6 key, and placement records
% written with the old key.
%
%   results = runtests('tests/test_localite_planning_export.m');

    properties
        Dir
        Img
        P           % parameters as after placement
    end

    properties (TestParameter)
        n_transducers = struct('one', 1, 'two', 2);
    end

    methods (TestMethodSetup)
        function make_subject(tc)
            tc.Dir = tempname;
            mkdir(tc.Dir);
            tc.addTeardown(@() rmdir(tc.Dir, 's'));

            % LAS T1, anisotropic voxels, every voxel unique
            tc.Img = uint16(reshape(1:12*14*16, [12 14 16]));
            m2m = fullfile(tc.Dir, 'seg', 'm2m_sub-001');
            anat = fullfile(tc.Dir, 'anat');
            mkdir(m2m); mkdir(anat);
            write_t1(fullfile(m2m, 'T1.nii'), tc.Img, [1.0 1.1 1.2], true);
            write_t1(fullfile(anat, 'sub-001_T1w.nii'), tc.Img, [1.0 1.1 1.2], true);

            p = struct();
            p.subject_id = 1;
            p.placement = struct('mode', 'manual', 'save_localite_t1', true);
            p.io = struct('dir_localite_export', fullfile(tc.Dir, 'export', 'sub-001'), ...
                'overwrite_files', 'never', 'output_affix', '');
            p.path = struct('seg', fullfile(tc.Dir, 'seg'), 'anat', anat, ...
                't1_pattern', 'sub-%03d_T1w.nii.gz');
            p.transducer = struct('trans_pos', {[2 7 15], [11 3 14]}, ...
                'focus_pos', {[6 7 6], [5 9 8]});
            tc.P = p;
        end
    end

    methods (Test, TestTags = {'placement'})

        function test_positions_point_at_same_anatomy(tc, n_transducers)
            p = tc.P;
            p.transducer = p.transducer(1:n_transducers);
            files = export_localite_planning(p);
            tc.verifyNumElements(files, 2);

            plan = niftiinfo(fullfile(p.io.dir_localite_export, 'sub-001_T1_forneuronav.nii'));
            tc.verifyEqual(plan.Transform.T, diag([1.0 1.1 1.2 1]), 'AbsTol', 1e-6);
            plan_img = niftiread(plan);

            tbl = read_tsv(fullfile(p.io.dir_localite_export, 'sub-001_placement_localite.tsv'));
            tc.verifyEqual(height(tbl), 2 * n_transducers);
            t1 = niftiinfo(fullfile(tc.Dir, 'seg', 'm2m_sub-001', 'T1.nii.gz'));
            for r = 1:height(tbl)
                vox = [tbl.voxel_x(r) tbl.voxel_y(r) tbl.voxel_z(r)];
                loc = [tbl.localite_x_mm(r) tbl.localite_y_mm(r) tbl.localite_z_mm(r)];
                pv = ras_to_grid(loc, plan);
                tc.verifyEqual(plan_img(pv(1), pv(2), pv(3)), tc.Img(vox(1), vox(2), vox(3)), ...
                    sprintf('row %d', r));
                ras = [vox - 1, 1] * t1.Transform.T;
                tc.verifyEqual([tbl.ras_x_mm(r) tbl.ras_y_mm(r) tbl.ras_z_mm(r)], ras(1:3), ...
                    'AbsTol', 0.005 + 1e-9);
            end
            tc.verifyEqual(unique(tbl.transducer)', 1:n_transducers);
            tc.verifyEqual(sort(unique(tbl.point))', {'focus', 'transducer'});
        end

        function test_off_writes_nothing(tc)
            p = tc.P;
            p.placement.save_localite_t1 = false;
            tc.verifyEmpty(export_localite_planning(p));
            tc.verifyFalse(isfolder(p.io.dir_localite_export));
        end

        function test_missing_key_writes_nothing(tc)
            p = tc.P;
            p.placement = rmfield(p.placement, 'save_localite_t1');
            tc.verifyEmpty(export_localite_planning(p));
        end

        function test_no_export_folder_warns(tc)
            p = tc.P;
            p.io.dir_localite_export = '';
            tc.verifyWarning(@() export_localite_planning(p), 'prestus:localite:noExportFolder');
        end

        function test_missing_segmentation_warns(tc)
            p = tc.P;
            p.path.seg = fullfile(tc.Dir, 'no_seg');
            tc.verifyWarning(@() export_localite_planning(p), 'prestus:localite:noT1');
        end

        function test_image_only_before_placement(tc)
            p = tc.P;
            files = export_localite_planning(p, Positions=false);
            tc.verifyEqual(files, {fullfile(p.io.dir_localite_export, 'sub-001_T1_forneuronav.nii')});
            tc.verifyFalse(isfile(fullfile(p.io.dir_localite_export, 'sub-001_placement_localite.tsv')));
        end

        function test_other_grid_skips_positions(tc)
            % Negative control: a placement T1 on another grid does not index
            % the planning image, so no positions are written
            p = tc.P;
            write_t1(fullfile(p.path.anat, 'sub-001_T1w.nii'), tc.Img(1:10, :, :), [1.0 1.1 1.2], true);
            files = tc.verifyWarning(@() export_localite_planning(p), 'prestus:localite:positionsFailed');
            tc.verifyNumElements(files, 1);
            tc.verifyFalse(isfile(fullfile(p.io.dir_localite_export, 'sub-001_placement_localite.tsv')));
        end

        function test_other_axis_order_skips_positions(tc)
            % Same size, but stored RAS instead of LAS: voxel indices differ
            p = tc.P;
            write_t1(fullfile(p.path.anat, 'sub-001_T1w.nii'), tc.Img, [1.0 1.1 1.2], false);
            tc.verifyWarning(@() export_localite_planning(p), 'prestus:localite:positionsFailed');
        end

        function test_existing_image_is_kept(tc)
            p = tc.P;
            planning = fullfile(p.io.dir_localite_export, 'sub-001_T1_forneuronav.nii');
            mkdir(p.io.dir_localite_export);
            fid = fopen(planning, 'w'); fprintf(fid, 'loaded in Localite'); fclose(fid);
            export_localite_planning(p);
            tc.verifyEqual(fileread(planning), 'loaded in Localite');
            tc.verifyTrue(isfile(fullfile(p.io.dir_localite_export, 'sub-001_placement_localite.tsv')));

            p.io.overwrite_files = 'always';
            export_localite_planning(p);
            tc.verifyEqual(niftiinfo(planning).ImageSize, [12 14 16]);
        end

        function test_v06_key_is_renamed(tc)
            c = struct('placement', struct('heuristic', struct('save_localite_t1', true)));
            c2 = tc.verifyWarning(@() upgrade_config_keys(c, 'x'), 'prestus:renamedConfigKey');
            tc.verifyTrue(logical(c2.placement.save_localite_t1));
            tc.verifyFalse(isfield(c2.placement, 'heuristic') && ...
                isfield(c2.placement.heuristic, 'save_localite_t1'));
        end

        function test_record_with_old_key_matches(tc)
            % Heuristic records written with heuristic.save_localite_t1 in their
            % settings compare equal to the same settings without it
            run_dir = fullfile(tc.Dir, 'run');
            mkdir(run_dir);
            signature = struct('mode', 'heuristic', ...
                'settings', struct('mni_target_mm', [1 2 3], 'save_localite_t1', true));
            trans_pos = [1 2 3]; focus_pos = [4 5 6]; %#ok<NASGU>
            save(fullfile(run_dir, 'placement_run.mat'), 'signature', 'trans_pos', 'focus_pos');
            rec = read_placement_record(run_dir);
            tc.verifyEqual(rec.signature.settings, struct('mni_target_mm', [1 2 3]));
        end
    end
end

function write_t1(path_nii, img, pixdim, las)
% T1 with a shifted origin, stored LAS (x decreasing with the first index) or RAS; gzipped.
    niftiwrite(img, path_nii);
    info = niftiinfo(path_nii);
    T = diag([pixdim .* [1 - 2 * las, 1, 1], 1]);   % row-vector convention
    T(4, 1:3) = [60 -80 -50];
    info.PixelDimensions = pixdim;
    info.Transform = affine3d(T);
    info.TransformName = 'Sform';
    niftiwrite(img, path_nii, info);
    gzip(path_nii);
    delete(path_nii);
end

function tbl = read_tsv(f)
    opts = detectImportOptions(f, 'FileType', 'text', 'Delimiter', '\t');
    opts = setvartype(opts, 'point', 'char');
    tbl = readtable(f, opts);
end
