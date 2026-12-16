classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'water'}) test_integration_water < matlab.unittest.TestCase
% TEST_INTEGRATION_WATER  End-to-end water pipeline integration test.
%
%   Runs the full prestus_pipeline with simulation.medium = 'water' using a
%   single-element bowl transducer on a small grid. No MRI, no SimNIBS, no GPU.
%   Expected runtime: ~2–5 min on CPU.
%
%   Run with:
%     results = runtests('tests/test_integration_water.m');

    properties
        SimPath   % temporary output directory
        Parameters
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.SimPath = fullfile(tempdir, sprintf('prestus_water_test_%s', ...
                                  datestr(now, 'yyyymmdd_HHMMSS')));
            mkdir(tc.SimPath);
            tc.Parameters = make_minimal_parameters(tc.SimPath);
            % matlab_cpu by design (no binaries needed): its C++ advice is expected;
            % a node without a display switches figures to software OpenGL
            tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                {'prestus:matlabSolver', 'MATLAB:hg:AutoSoftwareOpenGL'}));
        end
    end

    methods (TestMethodTeardown)
        function teardown(tc)
            if exist(tc.SimPath, 'dir')
                rmdir(tc.SimPath, 's');
            end
        end
    end

    % ------------------------------------------------------------------ %
    methods (Test, TestTags = {'water', 'pipeline'})

        function test_pipeline_runs_without_error(tc)
            % Pipeline should complete without throwing
            tc.verifyWarningFree(@() prestus_pipeline(tc.Parameters));
        end

        function test_output_csv_created(tc)
            prestus_pipeline(tc.Parameters);
            csv_files = dir(fullfile(tc.SimPath, '**', '*.csv'));
            tc.verifyNotEmpty(csv_files, 'Expected at least one CSV output table');
        end

        function test_no_t1_nifti_for_water(tc)
            % A water run has no T1 space: the acoustic maps are not exported
            % to NIfTI (layered and phantom runs are)
            prestus_pipeline(tc.Parameters);
            nii_files = dir(fullfile(tc.SimPath, '**', '*_T1w*.nii*'));
            tc.verifyEmpty(nii_files, 'A water run wrote T1-space NIfTI maps');
        end

        function test_intensity_positive(tc)
            % Read the output CSV and check Isppa > 0
            prestus_pipeline(tc.Parameters);
            % Summary table: sub-XXX_<medium><affix>.csv (io.filename_table)
            p = tc.Parameters;
            csv_name = sprintf('sub-%03d_%s%s.csv', p.subject_id, p.simulation.medium, p.io.output_affix);
            csv_files = dir(fullfile(tc.SimPath, '**', csv_name));
            tc.assertNotEmpty(csv_files, sprintf('Summary table %s not written', csv_name));
            tbl = readtable(fullfile(csv_files(1).folder, csv_files(1).name));
            tc.assertTrue(ismember('Isppa', tbl.Properties.VariableNames), 'Summary table has no Isppa column');
            tc.verifyGreaterThan(tbl.Isppa(1), 0, 'Isppa (I_sppa) should be positive');
        end

        function test_axisymmetric_water_runs(tc)
            % 2D axisymmetric should also complete without error
            p = tc.Parameters;
            p.grid.axisymmetric  = 1;
            p.grid.default_dims  = [73, 128];      % [2 x radial, axial], as test_telemetry_pipeline
            p.transducer.trans_pos = [37, 5];      % on the axis (centre row)
            p.transducer.focus_pos = [37, 64];
            p.io.output_affix    = '_test_2d';
            % acoustic only: the 2D-results advice for later thermal runs is expected
            tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture('prestus:axisym2dOutput'));
            tc.verifyWarningFree(@() prestus_pipeline(p));
        end

    end

end
