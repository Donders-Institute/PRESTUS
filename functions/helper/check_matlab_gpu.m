function [ok, detail] = check_matlab_gpu(options)
% CHECK_MATLAB_GPU  Check that MATLAB's GPU interface can open the GPU
%
% code_type matlab_gpu runs k-Wave on gpuArrays, and k-Wave queries the device
% (gpuDevice) during the simulation. This opens the device once before any
% computation; when that fails, detail suggests another backend
% (matlab_gpu_advice), e.g. for R2024a/b on partitioned (MIG) GPUs or a driver
% older than the MATLAB release needs.
%
% Use as:
%   [ok, detail] = check_matlab_gpu()
%
% Input (name-value, for tests):
%   Release - MATLAB release, e.g. "2024b" (default: version('-release'))
%   Probe   - function that opens the GPU and errors on failure (default: @gpuDevice)
%
% Output:
%   ok     - true when the GPU opened
%   detail - '' when ok, otherwise the message for the preflight report
%
% See also: CHECK_TOOL_AVAILABILITY, MATLAB_GPU_ADVICE

    arguments
        options.Release (1,1) string = string(version('-release'))
        options.Probe (1,1) function_handle = @() gpuDevice()
    end

    ok = true;
    detail = '';
    try
        options.Probe();
    catch err
        ok = false;
        detail = matlab_gpu_advice(err.message, Release=options.Release, AssumeGpu=true);
    end
end
