function note = matlab_mig_bug_note(release)
% MATLAB_MIG_BUG_NOTE  Warning text for MATLAB releases that cannot open partitioned GPUs
%
% MATLAB R2024a and R2024b cannot open partitioned (MIG) Nvidia GPUs: gpuDevice,
% canUseGPU and validateGPU fail with "Encountered error when calling NVML ...
% Invalid Argument". MathWorks fixed this in R2025a. Whole GPUs work.
%
% Use as:
%   note = matlab_mig_bug_note(version('-release'))
%
% Input:
%   release - MATLAB release, e.g. "2024b"
%
% Output:
%   note - the warning text for R2024a/R2024b, '' for any other release
%
% See also: CHECK_TOOL_AVAILABILITY, CHECK_MATLAB_GPU

    arguments
        release (1,1) string
    end

    note = '';
    if any(release == ["2024a", "2024b"])
        note = sprintf(['MATLAB R%s cannot open partitioned (MIG) GPUs, a MathWorks bug fixed in ' ...
            'R2025a. On a partitioned GPU, code_type matlab_gpu fails; cpp_gpu runs the acoustic ' ...
            'stage. Use MATLAB R2023b or R2025a or later to avoid it.'], release);
    end
end
