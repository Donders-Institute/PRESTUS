classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_pct_skull_definition < matlab.unittest.TestCase
% TEST_PCT_SKULL_DEFINITION  Pseudo-CT skull definition keys in the signature and the shell call.
%
% pct.air_touching_bone, pct.bone_floor, and pct.smoothing_sigma_mm are
% always recorded, so a pseudo-CT made before v0.7 (sidecar without them)
% matches no setting; absent keys equal the defaults; every key alone
% changes the signature; bad values stop. pct_create_pCT_run passes the
% three values to pct_create_pseudoCT.sh as arguments 12-14, sigma in mm.
% Pure logic.
%
%   results = runtests('tests/test_pct_skull_definition.m');

    methods (Test)
        function test_defaults_recorded(tc)
            [sig0, ~, ~, skull] = pct_signature(struct('pct', struct('skull_mapping', 'kosciessa')));
            tc.verifyEqual(skull, struct('air_touching_bone', 'air', 'bone_floor', 1, 'smoothing_sigma_mm', 0.5));
            tc.verifyEqual(sig0.air_touching_bone, 'air');
            tc.verifyEqual(sig0.bone_floor, 1);
            tc.verifyEqual(sig0.smoothing_sigma_mm, 0.5);
            p = struct('pct', struct('skull_mapping', 'kosciessa', 'air_touching_bone', "air", ...
                'bone_floor', true, 'smoothing_sigma_mm', 0.5));            % explicit defaults, YAML-style string
            tc.verifyEqual(pct_signature(p), sig0);
        end

        function test_earlier_sidecar_matches_no_setting(tc)
            earlier = struct('signature_version', 1, 'skull_mapping', 'kosciessa');
            for q = {struct(), struct('air_touching_bone', 'bone', 'bone_floor', 0), ...
                     struct('air_touching_bone', 'bone', 'bone_floor', 0, 'smoothing_sigma_mm', 0)}
                p = q{1}; p.skull_mapping = 'kosciessa';
                sig = pct_signature(struct('pct', p));
                tc.verifyNotEqual(rmfield_if(sig, 'segmentation'), earlier);
            end
        end

        function test_each_key_is_recorded(tc)
            % every key alone changes the signature (reference: the defaults)
            ref = pct_signature(struct('pct', struct('skull_mapping', 'kosciessa')));
            changes = {{'air_touching_bone', 'bone'}, {'bone_floor', 0}, {'smoothing_sigma_mm', 0}, {'smoothing_sigma_mm', 0.72}};
            for k = 1:numel(changes)
                q = struct('skull_mapping', 'kosciessa'); q.(changes{k}{1}) = changes{k}{2};
                sig = pct_signature(struct('pct', q));
                tc.verifyNotEqual(sig, ref, sprintf('%s = %s', changes{k}{1}, num2str(changes{k}{2})));
                tc.verifyEqual(sig.(changes{k}{1}), changes{k}{2});
            end
        end

        function test_bad_values_stop(tc)
            tc.verifyError(@() pct_signature(struct('pct', struct('skull_mapping', 'kosciessa', 'air_touching_bone', 'sinus'))), ...
                'prestus:pct:badAirTouchingBone');
            bad_sigma = {-1, [0.5 0.8], [], 'wide'};
            for k = 1:numel(bad_sigma)
                p = struct('pct', struct('skull_mapping', 'kosciessa')); p.pct.smoothing_sigma_mm = bad_sigma{k};
                tc.verifyError(@() pct_signature(p), 'prestus:pct:badSmoothingSigma');
            end
            p = struct('pct', struct('skull_mapping', 'kosciessa')); p.pct.bone_floor = [];
            tc.verifyError(@() pct_signature(p), 'prestus:pct:badBoneFloor');
        end

        function test_shell_call_passes_the_keys(tc)
            % arguments 12-14 of pct_create_pseudoCT, in pct_create_pCT_run's call
            src = fileread(which('pct_create_pCT_run'));
            tc.verifyNotEmpty(regexp(src, 'shell_quote_arg\(skull\.air_touching_bone\)', 'once'));
            tc.verifyNotEmpty(regexp(src, 'shell_quote_arg\(num2str\(skull\.bone_floor\)\)', 'once'));
            tc.verifyNotEmpty(regexp(src, 'skull\.smoothing_sigma_mm\)\)\);', 'once'));
            sh = fileread(fullfile(fileparts(which('pct_create_pCT_run')), 'pct_create_pseudoCT.sh'));
            tc.verifyNotEmpty(regexp(sh, 'air_touching_bone="\$\{12:-air\}"', 'once'));
            tc.verifyNotEmpty(regexp(sh, 'bone_floor="\$\{13:-1\}"', 'once'));
            tc.verifyNotEmpty(regexp(sh, 'smoothing_sigma_mm="\$\{14:-0\.5\}"', 'once'));
            tc.verifyNotEmpty(regexp(sh, 'SmoothImage 3 "\$pCT_PVC" "\$smoothing_sigma_mm" "\$pCT_PV_smooth" 1', 'once'), ...
                'sigma is passed to SmoothImage in mm (5th argument 1)');
            tc.verifyEmpty(regexp(sh, 'SmoothImage 3 "\$pCT_PVC" 0\.8', 'once'), 'no voxel-based smoothing left');
            n_fmt = numel(regexp(regexp(src, 'pct_create_pseudoCT %s[ %s]*''', 'match', 'once'), '%s'));
            tc.verifyEqual(n_fmt, 14, 'pct_create_pseudoCT takes 14 arguments');
        end
    end
end

function s = rmfield_if(s, f)
    if isfield(s, f)
        s = rmfield(s, f);
    end
end
