classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_pct_ute_preset < matlab.unittest.TestCase
% TEST_PCT_UTE_PRESET  Published pseudo-CT settings from the UTE sequence.
%
% pct_ute_preset reads the sequence from pct.ute_sequence, or with 'auto'
% from the UTE image's JSON sidecar, then its file name; it fills only empty
% keys. pct_signature stops when no skull mapping results.
% Pure logic (empty files in a temporary folder).
%
%   results = runtests('tests/test_pct_ute_preset.m');

    properties
        Dir
    end

    properties (TestParameter)
        % {file name, sidecar JSON ('' = none), expected sequence}
        case_ = struct( ...
            'sidecar_petra',  {{'sub-001_ute.nii.gz', '{"SequenceName": "*petra3d1"}', 'petra'}}, ...
            'sidecar_zte',    {{'sub-001_ute.nii.gz', '{"ProtocolName": "oZTEo_head"}', 'zte'}}, ...
            'filename_petra', {{'sub-001_acq-petra_T1w.nii.gz', '{"SequenceName": "tfl"}', 'petra'}}, ...
            'filename_zte',   {{'sub-001_acq-zte_T1w.nii', '', 'zte'}}, ...
            'both_named',     {{'sub-001_ute.nii.gz', '{"SeriesDescription": "petra vs zte"}', ''}}, ...
            'none_named',     {{'sub-001_ute.nii.gz', '', ''}})
    end

    methods (TestMethodSetup)
        function make_dir(tc)
            tc.Dir = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
        end
    end

    methods (Test)
        function test_sequence_inferred(tc, case_)
            p = make_params(tc, case_{1}, case_{2});
            [q, info] = pct_ute_preset(p);
            tc.verifyEqual(info.sequence, case_{3});
            want = struct('petra', 'cph2025', 'zte', 'miscouridou');
            if isempty(case_{3})
                tc.verifyEmpty(q.pct.skull_mapping);
                tc.verifyError(@() pct_signature(p), 'prestus:pct:noSkullMapping');
            else
                tc.verifyEqual(q.pct.skull_mapping, want.(case_{3}));
                [~, m] = pct_signature(p);
                tc.verifyEqual(m, want.(case_{3}));
            end
        end

        function test_presets(tc)
            p = make_params(tc, 'sub-001_ute.nii.gz', '');
            p.pct.ute_sequence = 'petra';
            [~, m, ute] = pct_signature(p);
            tc.verifyEqual({m, ute.normalisation, ute.invert}, {'cph2025', 'image_histogram_peaks', 0});
            p.pct.ute_sequence = 'ZTE';                                  % any case; not inverted
            [~, m, ute] = pct_signature(p);
            tc.verifyEqual({m, ute.normalisation, ute.invert}, {'miscouridou', 'brain_percentile', 0});
        end

        function test_set_keys_kept(tc)
            p = make_params(tc, 'sub-001_acq-zte_T1w.nii.gz', '');
            p.pct.ute_sequence = 'petra';                                % key beats the file name
            p.pct.ute_normalisation = 'soft_tissue_peak';
            p.pct.ute_invert = false;
            [~, m, ute] = pct_signature(p);
            tc.verifyEqual({m, ute.normalisation, ute.invert}, {'cph2025', 'soft_tissue_peak', 0});
            p.pct.skull_mapping = 'kosciessa';                           % legacy value still runs
            [~, m] = pct_signature(p);
            tc.verifyEqual(m, 'kosciessa');
        end

        function test_yaml_empty_strings_unset(tc)
            % A config file's '' reaches PRESTUS as the string "" (yaml.load):
            % it must count as unset, as the char '' does
            p = make_params(tc, 'sub-001_ute.nii.gz', '');               % no sequence found
            p.pct.ute_sequence = "auto";
            p.pct.skull_mapping = "miscouridou";
            p.pct.ute_normalisation = "";
            [~, m, ute] = pct_signature(p);                              % the line names the sequence
            tc.verifyEqual({m, ute.normalisation, ute.invert}, {'miscouridou', 'brain_percentile', 0});
            p.pct.skull_mapping = "";                                    % nothing to fill it: stops
            tc.verifyError(@() pct_signature(p), 'prestus:pct:noSkullMapping');
            p = make_params(tc, 'sub-001_acq-zte_T1w.nii.gz', '');       % sequence from the file name
            p.pct.skull_mapping = "";
            p.pct.ute_normalisation = "";
            [~, m, ute] = pct_signature(p);
            tc.verifyEqual({m, ute.normalisation, ute.invert}, {'miscouridou', 'brain_percentile', 0});
            p.pct.ute_sequence = "";                                     % "" behaves as 'auto'
            q = pct_ute_preset(p);
            tc.verifyEqual(q.pct.ute_normalisation, 'brain_percentile');
        end

        function test_line_names_sequence_when_unknown(tc)
            % sequence not found: a set cph2025 / miscouridou line fills the other keys
            % with its sequence's settings; other lines keep the plain defaults
            cases = {'cph2025', 'image_histogram_peaks'; 'miscouridou', 'brain_percentile'; ...
                     'treeby', 'soft_tissue_peak'; 'wiesinger', 'soft_tissue_peak'};
            for k = 1:size(cases, 1)
                p = make_params(tc, 'sub-001_ute.nii.gz', '');
                p.pct.skull_mapping = cases{k, 1};
                [~, m, ute] = pct_signature(p);
                tc.verifyEqual({m, ute.normalisation, ute.invert}, {cases{k, 1}, cases{k, 2}, 0}, cases{k, 1});
            end
            p = make_params(tc, 'sub-001_ute.nii.gz', '');               % set keys kept
            p.pct.skull_mapping = 'cph2025';
            p.pct.ute_normalisation = 'head_histogram_peak';
            p.pct.ute_invert = 1;
            [~, ~, ute] = pct_signature(p);
            tc.verifyEqual({ute.normalisation, ute.invert}, {'head_histogram_peak', 1});
            p = make_params(tc, 'sub-001_acq-zte_T1w.nii.gz', '');       % a found sequence beats the line
            p.pct.skull_mapping = 'cph2025';
            [~, ~, ute] = pct_signature(p);
            tc.verifyEqual(ute.normalisation, 'brain_percentile');
        end

        function test_yaml_nulls_unset(tc)
            % A config file's ~ reaches PRESTUS as a yaml.Null object (config_default's
            % pct.ute_invert), which isempty does not catch: every key must count as unset
            p = make_params(tc, 'sub-001_ute.nii.gz', '');
            for k = {'skull_mapping', 'ute_normalisation', 'ute_invert', 'ute_sequence'}
                p.pct.(k{1}) = yaml.Null;
            end
            p.pct.ute_sequence = 'zte';
            [~, m, ute] = pct_signature(p);
            tc.verifyEqual({m, ute.normalisation, ute.invert}, {'miscouridou', 'brain_percentile', 0});
            p.pct.ute_sequence = yaml.Null;                              % null sequence: as 'auto'
            p.pct.skull_mapping = 'cph2025';
            [~, m, ute] = pct_signature(p);
            tc.verifyEqual({m, ute.normalisation, ute.invert}, {'cph2025', 'image_histogram_peaks', 0});
            p.pct.ute_normalisation_percentile = yaml.Null;              % other UTE keys: default
            [~, ~, ute] = pct_signature(p);
            tc.verifyEqual(ute.percentile, 95);
        end

        function test_default_config_resolves(tc)
            % End to end from config_default.yaml (ute_invert: ~), pseudo-CT switched on
            % after loading as a script does: the signature must resolve (job 56780155 failed)
            p = load_parameters(struct('simulation', struct('debug', 0, 'interactive', 0)));
            p.pct.enabled = 1;
            p.pct.ute_sequence = 'petra';
            [~, m, ute] = pct_signature(p);
            tc.verifyEqual({m, ute.normalisation, ute.invert}, {'cph2025', 'image_histogram_peaks', 0});
        end

        function test_bad_sequence_stops(tc)
            p = make_params(tc, 'sub-001_ute.nii.gz', '');
            p.pct.ute_sequence = 'mprage';
            tc.verifyError(@() pct_ute_preset(p), 'prestus:pct:unknownUteSequence');
        end
    end
end

function p = make_params(tc, name, sidecar)
    fclose(fopen(fullfile(tc.Dir, name), 'w'));
    if ~isempty(sidecar)
        writelines(sidecar, fullfile(tc.Dir, [regexprep(name, '\.nii(\.gz)?$', '') '.json']));
    end
    pattern = regexprep(name, '^sub-001', 'sub-%03d');
    p = struct('subject_id', 1, ...
        'path', struct('anat', tc.Dir, 't2_pattern', pattern), ...
        'pct', struct('ute_sequence', 'auto', 'skull_mapping', '', 'ute_normalisation', '', 'ute_invert', []));
end
