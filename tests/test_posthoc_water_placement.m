classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_posthoc_water_placement < matlab.unittest.TestCase
% TEST_POSTHOC_WATER_PLACEMENT  The post-hoc free-water run keeps the head
% run's grid positions and does not place again.
%
% POSTHOC_WATER_PARAMETERS hands the finished head run's parameters to a new
% PRESTUS_PIPELINE run in water. By then transducer.trans_pos / focus_pos are
% indices of the run's simulation grid. The water run used to run the
% placement stage again: in manual voxel mode it overwrote the run's
% placement JSON with grid indices labelled T1 voxels; in the other modes it
% replaced the positions with T1 voxels (record reuse, Localite, MNI) or read
% grid indices as mm (manual ras). Checked for every placement mode and
% manual coordinate space; the head run's own parameters are the negative
% control (placement on, its coordinate space kept).
%
% RECORD_PLANNED_T1_POSITIONS records no T1 positions in free water and
% removes inherited ones; for a layered medium it records them as before.
%
%   Run with:   results = runtests('tests/test_posthoc_water_placement.m');
%
% See also: POSTHOC_WATER_PARAMETERS, RECORD_PLANNED_T1_POSITIONS,
%           PREPROC_TRANSDUCER_PLACEMENT, MANUAL_COORDINATE_SPACE

    properties (TestParameter)
        mode  = {'manual', 'localite', 'heuristic', 'mni', 'plantus', 'tus_entry'}
        space = {'voxel', 'ras', 'mni'}
    end

    methods (Test)

        function waterRunSkipsPlacement(tc, mode)
            p = head_run(mode, 'voxel');
            w = posthoc_water_parameters(p, 1);
            tc.verifyEqual(w.modules.run_transducer_placement, 0, mode);
            tc.verifyEqual(manual_coordinate_space(w), 'voxel', mode);
            tc.verifyEqual(w.transducer(1).trans_pos, p.transducer(1).trans_pos, ...
                'grid positions kept');
            tc.verifyEqual(w.transducer(1).focus_pos, p.transducer(1).focus_pos);
            % negative control: the head run itself still places
            tc.verifyEqual(p.modules.run_transducer_placement, 1);
        end

        function manualSpaceBecomesVoxel(tc, space)
            p = head_run('manual', space);
            w = posthoc_water_parameters(p, 1);
            tc.verifyEqual(manual_coordinate_space(w), 'voxel', space);
            tc.verifyEqual(manual_coordinate_space(p), space, ...
                'negative control: the head run keeps its coordinate space');
        end

        function eachTransducerKeepsItsGridPosition(tc)
            p = head_run('heuristic', 'voxel');
            p.transducer(2) = p.transducer(1);
            p.transducer(2).trans_pos = [20 30 5];
            p.transducer(2).focus_pos = [20 30 45];
            w = posthoc_water_parameters(p, 2);
            tc.verifyEqual(w.modules.run_transducer_placement, 0);
            tc.verifyEqual(w.transducer.trans_pos, [20 30 5]);
            tc.verifyEqual(w.transducer.focus_pos, [20 30 45]);
        end

        function noPlacementSectionStillWorks(tc)
            p = head_run('manual', 'voxel');
            p = rmfield(p, 'placement');
            w = posthoc_water_parameters(p, 1);
            tc.verifyEqual(w.modules.run_transducer_placement, 0);
            tc.verifyFalse(isfield(w, 'placement'), 'no placement section added');
        end

        function waterRecordsNoT1Positions(tc)
            p = head_run('manual', 'voxel');
            p.state.planned_trans_t1_vox = [70 80 90];   % inherited from the head run
            p.state.planned_focus_t1_vox = [70 80 130];
            p.state.other = 1;
            w = record_planned_t1_positions(posthoc_water_parameters(p, 1));
            tc.verifyFalse(isfield(w.state, 'planned_trans_t1_vox'));
            tc.verifyFalse(isfield(w.state, 'planned_focus_t1_vox'));
            tc.verifyEqual(w.state.other, 1, 'other state kept');
        end

        function layeredRecordsT1Positions(tc)
            % negative control: a head run records its placed T1 voxels
            p = head_run('manual', 'voxel');
            p.transducer(2) = p.transducer(1);
            p.transducer(2).trans_pos = [20 30 5];
            p.transducer(2).focus_pos = [20 30 45];
            q = record_planned_t1_positions(p);
            tc.verifyEqual(q.state.planned_trans_t1_vox, [10 12 3; 20 30 5]);
            tc.verifyEqual(q.state.planned_focus_t1_vox, [10 12 50; 20 30 45]);
            p.transducer(2).focus_pos = [];
            q = record_planned_t1_positions(p);
            tc.verifyEmpty(q.state.planned_focus_t1_vox, 'any unset position gives []');
        end

    end
end

function p = head_run(mode, space)
% A finished layered run as POSTHOC_WATER_PARAMETERS receives it: positions
% are grid indices, the placement section as configured.
    p = struct();
    p.subject_id = 1;
    p.simulation = struct('medium', 'layered', 'debug', 0);
    p.modules = struct('run_transducer_placement', 1, 'run_posthoc_water_sims', 1, ...
        'run_heating_sims', 1);
    p.grid = struct('dims', [40 40 60]);
    p.io = struct('output_affix', '_run', 'log_file', 'x.log');
    p.hpc = struct();
    p.placement = struct('mode', mode, 'manual', struct('coordinate_space', space));
    p.transducer = struct('type', 'annular', 'trans_pos', [10 12 3], 'focus_pos', [10 12 50]);
end
