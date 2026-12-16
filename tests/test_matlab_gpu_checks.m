classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_matlab_gpu_checks < matlab.unittest.TestCase
% TEST_MATLAB_GPU_CHECKS  Backend advice when MATLAB's GPU interface fails.
%
% Over every release from R2021a to R2026b:
%   - matlab_mig_bug_note warns for R2024a and R2024b only (MathWorks MIG bug,
%     fixed in R2025a)
%   - the NVML error names the bug and suggests cpp_gpu under R2024a/b only;
%     R2025a with the same error is the negative control
%   - other GPU failures (driver) suggest the CPU code types and the Python
%     backends, not the bug
%   - errors that are not MATLAB GPU failures (out of GPU memory, a k-Wave input
%     error) get no advice, so the caller rethrows them unchanged
%   - check_matlab_gpu, with a fake probe in place of gpuDevice, passes when the
%     probe succeeds and returns the advice when it fails
%
% Run with:   results = runtests('tests/test_matlab_gpu_checks.m');

    properties (Constant)
        Releases  = ["2021a" "2021b" "2022a" "2022b" "2023a" "2023b" ...
                     "2024a" "2024b" "2025a" "2025b" "2026a" "2026b"]
        Buggy     = ["2024a" "2024b"]
        NvmlMsg   = 'Encountered error when calling NVML. The NVML error was: Invalid Argument.'
        DriverMsg = 'GPU computing in MATLAB requires a newer graphics driver.'
        OtherMsgs = {'Out of memory on device. To view more detail about available memory on the GPU, use ''gpuDevice()''.', ...
                     'The sensor mask must be a binary grid.'}
    end

    methods (Test)
        function note_only_for_buggy_releases(tc)
            for r = tc.Releases
                note = matlab_mig_bug_note(r);
                if any(r == tc.Buggy)
                    tc.verifySubstring(note, 'R2025a', r);
                    tc.verifySubstring(note, char("R" + r), r);
                else
                    tc.verifyEmpty(note, r);
                end
            end
        end

        function nvml_error_advice(tc)
            for r = tc.Releases
                a = matlab_gpu_advice(tc.NvmlMsg, Release=r);
                tc.verifySubstring(a, 'NVML', r);
                tc.verifySubstring(a, 'cpp_cpu', r);
                if any(r == tc.Buggy)
                    tc.verifySubstring(a, 'MathWorks bug', r);
                    tc.verifySubstring(a, 'code_type cpp_gpu', r);
                else
                    tc.verifyTrue(~contains(a, 'MathWorks bug'), r);
                    tc.verifySubstring(a, 'jwave', r);
                end
            end
        end

        function driver_error_advice(tc)
            for r = tc.Releases
                a = matlab_gpu_advice(tc.DriverMsg, Release=r);
                tc.verifySubstring(a, 'newer graphics driver', r);
                tc.verifySubstring(a, 'cpp_cpu', r);
                tc.verifySubstring(a, 'babelbrain', r);
                tc.verifyTrue(~contains(a, 'MathWorks bug'), r);
            end
        end

        function other_errors_get_no_advice(tc)
            for r = tc.Releases
                for k = 1:numel(tc.OtherMsgs)
                    tc.verifyEmpty(matlab_gpu_advice(tc.OtherMsgs{k}, Release=r), ...
                        sprintf('%s: %s', r, tc.OtherMsgs{k}));
                end
            end
        end

        function check_matlab_gpu_uses_probe(tc)
            for r = tc.Releases
                [ok, detail] = check_matlab_gpu(Release=r, Probe=@() true);
                tc.verifyTrue(ok, r);
                tc.verifyEmpty(detail, r);
                [ok, detail] = check_matlab_gpu(Release=r, Probe=@() error('test:nvml', tc.NvmlMsg));
                tc.verifyFalse(ok, r);
                tc.verifyEqual(detail, matlab_gpu_advice(tc.NvmlMsg, Release=r), r);
            end
        end
    end
end
