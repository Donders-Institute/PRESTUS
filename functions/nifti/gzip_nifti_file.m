function gz_path = gzip_nifti_file(nii_path)
% GZIP_NIFTI_FILE  Compress a written .nii to .nii.gz in place and remove the .nii
%
% macOS and Linux: the system gzip program, because MATLAB's Java-based
% compression fails under macOS Full Disk Access restrictions. Windows, or
% where no gzip program is installed: MATLAB's GZIP. An existing .nii.gz of
% the same name is replaced.
%
% Use as:
%   gz_path = gzip_nifti_file('/out/sub-001_transducer.nii')
%
% Input:
%   nii_path - (1,:) char, path of an existing .nii file
%
% Output:
%   gz_path - (1,:) char, the .nii.gz written next to it
%
% See also: NIFTI_TO_T1W, WRITE_TRANSDUCER_NIFTI, RUN_COMMAND

arguments
    nii_path (1,:) char {mustBeFile}
end

gz_path = [nii_path '.gz'];
if isfile(gz_path)
    delete(gz_path);
end
status = 127;
msg = '';
if ~ispc
    % argv, no shell: nii_path reaches gzip as one literal argument
    [status, msg] = run_command({'gzip', '-f', nii_path});
end
if status ~= 0 && (ispc || ~gzip_program_exists())
    gzip(nii_path);           % MATLAB's own; writes nii_path.gz next to it
    delete(nii_path);
    status = 0;
end
if status ~= 0 || ~isfile(gz_path)
    error('gzip_nifti_file:gzipFailed', 'gzip failed for %s: %s', nii_path, strtrim(msg));
end
end

function tf = gzip_program_exists()
    tf = run_command({'gzip', '--version'}) == 0;
end
