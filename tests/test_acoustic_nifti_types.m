classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_acoustic_nifti_types < matlab.unittest.TestCase
% TEST_ACOUSTIC_NIFTI_TYPES  io.save_* flags select the acoustic NIfTI maps.
%
%   Every on/off combination of io.save_Itp, _Ipa, _Ita, _MI, _pressure, with
%   and without timing.pd and an Ita volume: each map is written exactly when
%   its flag (and its precondition) holds, in a fixed order, and Itp is kept
%   when there is no Ipa map. The defaults and the global io.save_matrices
%   (which governs intermediate matrices, not maps) leave all maps on.
%
%   results = runtests('tests/test_acoustic_nifti_types.m');

    methods (Test)

        function defaults_write_every_map(tc)
            types = acoustic_nifti_types(struct(), true, true);
            tc.verifyEqual(types, ["Itp" "Ipa" "Ita" "MI" "pressure"]);
            p = load_parameters();
            types = acoustic_nifti_types(p.io, true, true);
            tc.verifyEqual(types, ["Itp" "Ipa" "Ita" "MI" "pressure"], ...
                'config_default.yaml should leave every acoustic map on');
        end

        function save_matrices_does_not_switch_maps(tc)
            % negative control: the global matrix flag is not a map flag
            types = acoustic_nifti_types(struct('save_matrices', 0), true, true);
            tc.verifyEqual(types, ["Itp" "Ipa" "Ita" "MI" "pressure"]);
        end

        function every_flag_combination(tc)
            names = ["Itp" "Ipa" "Ita" "MI" "pressure"];
            for bits = 0:31
                on = logical(bitget(bits, 1:5));
                io = struct();
                for k = 1:5
                    io.(char("save_" + names(k))) = double(on(k));
                end
                for has_pd = [false true]
                    for has_ita = [false true]
                        [types, forced] = acoustic_nifti_types(io, has_pd, has_ita);
                        want = on;
                        want(2) = on(2) && has_pd;
                        want(3) = on(3) && has_ita;
                        exp_forced = ~on(1) && ~want(2);
                        want(1) = on(1) || exp_forced;
                        msg = sprintf('flags %s, pd %d, Ita %d', mat2str(on), has_pd, has_ita);
                        tc.verifyEqual(types, names(want), msg);
                        tc.verifyEqual(forced, exp_forced, msg);
                    end
                end
            end
        end

        function empty_flag_means_default_on(tc)
            io = struct('save_Itp', [], 'save_MI', [], 'save_pressure', []);
            tc.verifyEqual(acoustic_nifti_types(io, false, false), ["Itp" "MI" "pressure"]);
        end

    end
end
