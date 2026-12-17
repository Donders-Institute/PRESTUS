classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_pipeline_partitions < matlab.unittest.TestCase
% TEST_PIPELINE_PARTITIONS  Chained pipelines keep the configured hpc.partition.
%
% ASYNC_TRANSDUCER_PIPELINE and MULTI_ISPPA_PIPELINE removed hpc.partition
% from every stage without a <stage>_partition option, so HPC_SUBMIT_JOB fell
% back to 'gpu' (nexus_demo async run, 9 Dec: P100, 6 h, instead of the
% configured queue). Every stage now keeps the configured partition, and a
% stage option still overrides it.
%
% prestus_pipeline_start is replaced by a recorder (as in
% TEST_UNCERTAINTY_NESTING), so the job graph is built without submitting.
%
%   results = runtests('tests/test_pipeline_partitions.m');
%
% See also: ASYNC_TRANSDUCER_PIPELINE, MULTI_ISPPA_PIPELINE, HPC_SUBMIT_JOB

    properties
        TmpDir
        StubDir
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.TmpDir  = tempname;
            tc.StubDir = fullfile(tc.TmpDir, 'stubs');
            mkdir(tc.StubDir);
            write_lines(fullfile(tc.StubDir, 'prestus_pipeline_start.m'), { ...
                'function [job_id, jobs] = prestus_pipeline_start(parameters, options) %#ok<INUSD>'
                '    rec = getappdata(0, ''prestus_test_partitions'');'
                '    job_id = 2000 + numel(rec);'
                '    rec{end+1} = parameters;'
                '    setappdata(0, ''prestus_test_partitions'', rec);'
                '    jobs = struct();'
                'end'});
            addpath(tc.StubDir);
            setappdata(0, 'prestus_test_partitions', {});
            tc.addTeardown(@() rmdir(tc.TmpDir, 's'));
            tc.addTeardown(@() rmpath(tc.StubDir));
            tc.addTeardown(@() rmappdata(0, 'prestus_test_partitions'));
        end
    end

    methods (Test)

        function asyncStagesKeepThePartition(tc)
            evalc('async_transducer_pipeline(async_parameters(tc.TmpDir))');
            parts = recorded_partitions();
            tc.verifyGreaterThan(numel(parts), 2, 'several stages submitted');
            tc.verifyEqual(unique(parts), {'gpu40g'});
        end

        function asyncStageOptionOverrides(tc)
            % negative control: the option still reaches its stage only
            evalc('async_transducer_pipeline(async_parameters(tc.TmpDir), struct(''acoustic_partition'', ''gpu80g''))');
            parts = recorded_partitions();
            tc.verifyEqual(sort(unique(parts)), {'gpu40g', 'gpu80g'});
        end

        function multiIsppaStagesKeepThePartition(tc)
            evalc('multi_isppa_pipeline(sweep_parameters(tc.TmpDir))');
            parts = recorded_partitions();
            tc.verifyGreaterThan(numel(parts), 2, 'several stages submitted');
            tc.verifyEqual(unique(parts), {'gpu40g'});
        end

        function multiIsppaStageOptionOverrides(tc)
            evalc('multi_isppa_pipeline(sweep_parameters(tc.TmpDir), struct(''summary_partition'', ''batch''))');
            parts = recorded_partitions();
            tc.verifyEqual(sort(unique(parts)), {'batch', 'gpu40g'});
        end

    end
end

function p = gpu_parameters(tmp)
    p = make_minimal_parameters(fullfile(tmp, 'sims'));
    p.platform              = 'slurm';
    p.simulation.medium     = 'layered';
    p.simulation.code_type  = 'matlab_gpu';
    p.hpc.partition         = 'gpu40g';
    p.modules.run_heating_sims     = 1;
    p.modules.run_thermal_analysis = 1;
end

function p = async_parameters(tmp)
    p = gpu_parameters(tmp);
    p.transducer(2) = p.transducer(1);
    p.transducer(2).trans_pos = p.transducer(1).trans_pos + [4 0 0];
    p.simulation.transducer_coupling = 'async';
    p.transducer(1).target_isppa_wcm2 = 20;
    p.transducer(2).target_isppa_wcm2 = 20;
end

function p = sweep_parameters(tmp)
    p = gpu_parameters(tmp);
    p.transducer(1).target_isppa_wcm2 = [10 30];
end

function parts = recorded_partitions()
    rec = getappdata(0, 'prestus_test_partitions');
    parts = cellfun(@(p) partition_of(p), rec, 'UniformOutput', false);
end

function s = partition_of(p)
    s = '<none>';
    if isfield(p, 'hpc') && isfield(p.hpc, 'partition') && ~isempty(p.hpc.partition)
        s = char(p.hpc.partition);
    end
end

function write_lines(file, lines)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', lines{:});
    fclose(fid);
end
