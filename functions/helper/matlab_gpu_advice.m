function advice = matlab_gpu_advice(msg, options)
% MATLAB_GPU_ADVICE  Suggest another backend when MATLAB's GPU interface fails
%
% Turns a MATLAB GPU error into advice on what to run instead:
%   - R2024a/R2024b with an NVML error: the MathWorks MIG bug (fixed in R2025a);
%     only device queries fail, so code_type cpp_gpu (k-Wave CUDA binary) is the
%     first alternative
%   - any other MATLAB GPU failure (e.g. a driver older than the release needs):
%     MATLAB cannot use the GPU at all, so the k-Wave CPU code types, another
%     MATLAB release, or the Python backends (jwave, BabelBrain), which use the
%     GPU without MATLAB
% Returns '' when msg is not a MATLAB GPU error, unless AssumeGpu is true.
%
% Use as:
%   advice = matlab_gpu_advice(err.message)
%   advice = matlab_gpu_advice(err.message, AssumeGpu=true)   % msg came from gpuDevice
%
% Input:
%   msg               - error message (char or string)
%   options.Release   - MATLAB release, e.g. "2024b" (default: version('-release'))
%   options.AssumeGpu - treat msg as a GPU error even if it does not look like one
%
% Output:
%   advice - text for the error message, '' when msg is not a MATLAB GPU error
%
% See also: CHECK_MATLAB_GPU, MATLAB_MIG_BUG_NOTE, CHECK_TOOL_AVAILABILITY

    arguments
        msg {mustBeText}
        options.Release (1,1) string = string(version('-release'))
        options.AssumeGpu (1,1) logical = false
    end

    msg = strtrim(regexprep(char(msg), '\s+', ' '));
    % Messages that mean MATLAB cannot open the device (not e.g. out of GPU memory)
    is_gpu = options.AssumeGpu || contains(msg, {'NVML', 'graphics driver', ...
        'No supported GPU', 'no GPU device', 'CUDA driver'}, 'IgnoreCase', true);
    advice = '';
    if ~is_gpu
        return
    end

    rel = char(options.Release);
    note = matlab_mig_bug_note(options.Release);
    if ~isempty(note) && contains(msg, 'NVML')
        advice = sprintf(['MATLAB cannot open this GPU (%s). %s Alternatives: simulation.code_type ' ...
            'cpp_gpu (the same k-Wave solver as a CUDA binary), matlab_cpu or cpp_cpu (slower).'], ...
            msg, note);
    else
        advice = sprintf(['MATLAB R%s cannot use the GPU: %s Alternatives: simulation.code_type ' ...
            'cpp_cpu or matlab_cpu (slower), another MATLAB release, or acoustic_backend jwave or ' ...
            'babelbrain (EXPERIMENTAL), which use the GPU without MATLAB. code_type cpp_gpu runs ' ...
            'the acoustic stage without MATLAB''s GPU interface, but its thermal stage uses it.'], ...
            rel, msg);
    end
end
