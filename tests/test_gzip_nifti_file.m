classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_gzip_nifti_file < matlab.unittest.TestCase
% TEST_GZIP_NIFTI_FILE  .nii -> .nii.gz in place, on every system.
%
% GZIP_NIFTI_FILE uses the system gzip on macOS and Linux and MATLAB's GZIP on
% Windows (no gzip program there); either way the .nii.gz holds the same
% image, the .nii is gone, and an older .nii.gz is replaced.
%
%   results = runtests('tests/test_gzip_nifti_file.m');

    methods (Test)

        function test_compresses_in_place(tc)
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            nii = fullfile(d, 'img_th0.50mm.nii');      % a dot in the name, as PRESTUS affixes have
            img = reshape(single(1:24), 2, 3, 4);
            niftiwrite(img, nii);
            gz = gzip_nifti_file(nii);
            tc.verifyEqual(gz, [nii '.gz']);
            tc.verifyFalse(isfile(nii));
            tc.verifyEqual(niftiread(gz), img);
        end

        function test_replaces_an_older_gz(tc)
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            nii = fullfile(d, 'img.nii');
            niftiwrite(zeros(2, 2, 2, 'single'), nii);
            gzip_nifti_file(nii);
            niftiwrite(ones(2, 2, 2, 'single'), nii);
            gz = gzip_nifti_file(nii);
            tc.verifyEqual(niftiread(gz), ones(2, 2, 2, 'single'));
        end

        function test_missing_file_errors(tc)                 % negative control
            tc.verifyError(@() gzip_nifti_file(fullfile(tempdir, 'prestus_no_such_file.nii')), ...
                'MATLAB:validators:mustBeFile');
        end
    end
end
