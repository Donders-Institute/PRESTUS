classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_uncertainty_fov < matlab.unittest.TestCase
% TEST_UNCERTAINTY_FOV  Uncertainty mode with the bound variants in a partial
% acoustic FOV (simulation.uncertainty_fov = 'partial'); no simulation.
%
%   - Reliability criterion (UNCERTAINTY_FOV_MISMATCH): which metrics a
%     partial FOV estimates within 5 % of the whole grid, per metric kind,
%     with guards and controls.
%   - Job graph: prestus_pipeline_start and prestus_pipeline are replaced by
%     recorders, so UNCERTAINTY_PIPELINE builds its stages without simulating.
%   - Report: GENERATE_UNCERTAINTY_REPORT shows the bound variants as
%     simulated for reliable metrics, no bounds for the others, and writes
%     the comparison table.
%
%   Run with:   results = runtests('tests/test_uncertainty_fov.m');
%
% See also: UNCERTAINTY_PIPELINE, UNCERTAINTY_FOV_MISMATCH

    properties
        TmpDir
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.TmpDir = tempname;
            stub_dir  = fullfile(tc.TmpDir, 'stubs');
            mkdir(stub_dir);
            write_recorders(stub_dir);
            addpath(stub_dir);
            setappdata(0, 'prestus_test_jobs', {});
            tc.addTeardown(@() rmdir(tc.TmpDir, 's'));
            tc.addTeardown(@() rmappdata_safe());
            tc.addTeardown(@() rmpath_safe(stub_dir));
        end
    end

    methods (Test)

        % ---- reliability criterion -------------------------------------

        function everyMetricKindIsClassified(tc)
            % Magnitudes by value, absolute temperatures by their rise, focus
            % geometry and descriptors never certified (all metrics-table
            % families of the Ernie validation run, 2026-12-22)
            rise  = {'maxT', 'maxT_brain', 'maxT_skull', 'maxT_skin', 'endT', 'endT_brain', 'maxT_target'};
            value = {'Isppa', 'Ispta', 'Isptp', 'Isppa_brain', 'Isppa_after_exitplane', 'Ipa_target', ...
                     'Ptp_target', 'Psptp', 'Psptp_aircav', 'MI_tc', 'MI_global', 'MI_nearmax_skull', ...
                     'P_nearmax_brain', 'P_mean_global', 'riseT_brain', 'riseT_mean_brain', 'riseT37', ...
                     'riseT37_skin', 'rise_endT_brain', 'CEM43_brain', 'CEM43_end_skull', 'maxCEM43', ...
                     'maxCEM43end', 'Ipa_mean_skull', 'TIC', 'TIC_limit', 'freefield_isppa_wcm2'};
            geometry = {'real_focal_distance_bowl_mm', 'real_focal_distance_ep_mm', 'focal_fwhm_axial_mm', ...
                        'focal_6dB_lateral_min_mm', 'focal_centroid_3dB_ep_mm', 'focal_flhm_center_bowl_mm', ...
                        'focal_vol_6dB_mm3', 'halfmax_ISPPA_volume_brain_mm3', 'Ipa_target_radius', ...
                        'Ix_brain_vox', 'focus_pos_vox_1', 'trans_pos_vox_3', 'TIC_Deq_mm', ...
                        'TIC_max_exposure_s', 'aircav_beam_frac_max', 'aircav_beam_frac_depth_mm', ...
                        'aircav_flag', 'aircav_n_vox', 'aircav_rel_db', 'freq_Hz', 'subject_id', 'IsppaScale'};
            for n = rise,     tc.verifyEqual(uncertainty_fov_metric_kind(n{1}), 'rise',     n{1}); end
            for n = value,    tc.verifyEqual(uncertainty_fov_metric_kind(n{1}), 'value',    n{1}); end
            for n = geometry, tc.verifyEqual(uncertainty_fov_metric_kind(n{1}), 'geometry', n{1}); end
        end

        function reliabilityPerMetric(tc)
            [full, fov] = default_tables();
            m = uncertainty_fov_mismatch(full, fov, struct('brain', 37, 'skull', 36));
            r = @(name) m.reliable(strcmp(m.metric, name));
            d = @(name) m.diff_pct(strcmp(m.metric, name));
            reliable   = {'Isppa_brain', 'riseT_brain', 'maxT', 'Psptp_aircav'};
            % geometry is never reliable, also at -1.7 % (focal distance) or 0 % (subject_id)
            unreliable = {'MI_brain', 'maxT_brain', 'maxT_skull', 'CEM43_brain', ...
                          'Ipa_target', 'Ptp_target', 'Ix_brain_vox', 'real_focal_distance_bowl_mm', 'subject_id'};
            for n = reliable,   tc.verifyTrue(r(n{1}),  [n{1} ' should be reliable']); end
            for n = unreliable, tc.verifyFalse(r(n{1}), [n{1} ' should not be reliable']); end
            tc.verifyEqual(d('Isppa_brain'), -3, 'AbsTol', 1e-9);
            % absolute temperature: 0.5 % apart as a value, 20 % apart as a rise
            tc.verifyEqual(d('maxT_brain'), -20, 'AbsTol', 1e-9);
            tc.verifyEqual(m.baseline(strcmp(m.metric, 'maxT_skull')), 36, 'tissue baseline');
            tc.verifyEqual(m.baseline(strcmp(m.metric, 'maxT')), 37, 'no tissue suffix: 37');
            tc.verifyEqual(d('maxT_skull'), -50, 'AbsTol', 1e-9);
        end

        function toleranceIsInclusiveAndAdjustable(tc)
            [full, fov] = default_tables();
            m = uncertainty_fov_mismatch(full, fov, 37, 20);
            tc.verifyTrue(m.reliable(strcmp(m.metric, 'MI_brain')), '-20 % is reliable at a 20 % tolerance');
            m = uncertainty_fov_mismatch(full, fov, 37, 0);
            tc.verifyEqual(m.metric(m.reliable)', {'maxT'}, 'tolerance 0: only equal values');
        end

        function invalidValuesAreNotReliable(tc)
            [full, fov] = default_tables();
            fov.Isppa_brain  = NaN;     % missing
            full.CEM43_brain = Inf;     % not finite
            full.MI_brain    = 0;       % no reference value to compare with
            full.riseT_brain = 0; fov.riseT_brain = 0;   % both zero: equal
            m = uncertainty_fov_mismatch(full, fov, 37);
            for n = {'Isppa_brain', 'CEM43_brain', 'MI_brain'}
                row = strcmp(m.metric, n{1});
                tc.verifyFalse(m.reliable(row), n{1});
                tc.verifyTrue(isnan(m.diff_pct(row)), [n{1} ' difference not computable']);
            end
            tc.verifyTrue(m.reliable(strcmp(m.metric, 'riseT_brain')), 'two zeros are equal');
        end

        function identicalDefaultsAreAllReliable(tc)
            % Negative control: no difference, every magnitude reliable (geometry never)
            full = default_tables();
            m = uncertainty_fov_mismatch(full, full, 37);
            geo = strcmp(m.kind, 'geometry');
            tc.verifyTrue(all(m.reliable(~geo)));
            tc.verifyFalse(any(m.reliable(geo)));
            tc.verifyEqual(m.diff_pct, zeros(height(m), 1));
        end

        % ---- job graph ---------------------------------------------------

        function matlabStagesAndGrids(tc)
            for configured = [false true]
                setappdata(0, 'prestus_test_jobs', {});
                p = base_parameters(tc.TmpDir, 'matlab');
                p.simulation.uncertainty_fov = 'partial';
                if configured
                    p.grid.acoustic_fov_length_mm   = 110;
                    p.grid.acoustic_fov_diameter_mm = 70;
                    want = {110, 70};
                else
                    want = {'auto', 'auto'};
                end
                uncertainty_pipeline(p);
                jobs = recorded();
                % stage 1, five variants, the partial-FOV default, the report
                tc.verifyNumElements(jobs, 8);
                % stage 1 resolves a library drive, so it keeps the target
                tc.verifyEqual(jobs{1}.p.transducer(1).target_isppa_wcm2, 30, ...
                    'stage 1 keeps the scalar target');
                names = {uncertainty_variants().name};
                for v = 1:numel(names)
                    tc.verifyEqual(jobs{v + 1}.p.uncertainty.variant, names{v}, 'variant named for its report');
                    tc.verifyFalse(logical(jobs{v + 1}.p.uncertainty.bounds_edited), names{v});
                    g = jobs{v + 1}.p.grid;
                    if strcmp(names{v}, 'default')
                        tc.verifyEmpty(g.acoustic_fov_length_mm, 'default runs on the whole grid');
                        tc.verifyEmpty(g.acoustic_fov_diameter_mm, 'default runs on the whole grid');
                    else
                        tc.verifyEqual({g.acoustic_fov_length_mm, g.acoustic_fov_diameter_mm}, want, names{v});
                    end
                end
                ref = jobs{7};
                tc.verifyEqual(ref.p.uncertainty.variant, 'default', 'the FOV reference is the default medium');
                tc.verifyEqual(ref.p.io.output_affix, [p.io.output_affix '_desc-defaultfov']);
                tc.verifyEqual({ref.p.grid.acoustic_fov_length_mm, ref.p.grid.acoustic_fov_diameter_mm}, want);
                tc.verifyEqual(get_field(ref.p, {'medium_properties'}, []), ...
                    get_field(jobs{2}.p, {'medium_properties'}, []), 'the reference uses the default medium');
                tc.verifyEqual(logical(ref.p.modules.run_heating_sims), true);
                tc.verifyEqual(ref.p.io.preproc_affix, p.io.output_affix, 'reference reuses the stage-1 head/grid');
                tc.verifyEqual(ref.p.io.medium_affix, ref.p.io.output_affix);
                rep = jobs{8};
                tc.verifyEqual(rep.p.modules.uncertainty_report, 1);
                tc.verifyEqual(rep.p.uncertainty.fov_reference_affix, ref.p.io.output_affix);
                for k = 1:numel(jobs)
                    tc.verifyFalse(logical(jobs{k}.p.simulation.uncertainty), 'no job re-enters uncertainty mode');
                end
            end
        end

        function variantsMarkEditedBounds(tc)
            % Only the variant with an override is marked edited (its report says
            % so); the others, and the default, are not.
            setappdata(0, 'prestus_test_jobs', {});
            p = base_parameters(tc.TmpDir, 'matlab');
            p.simulation.uncertainty_overrides = struct('temp_high', struct('brain', struct('sound_speed', 1600)));
            uncertainty_pipeline(p);
            jobs = recorded();
            names = {uncertainty_variants().name};
            for v = 1:numel(names)
                tc.verifyEqual(jobs{v + 1}.p.uncertainty.variant, names{v});
                tc.verifyEqual(logical(jobs{v + 1}.p.uncertainty.bounds_edited), strcmp(names{v}, 'temp_high'), names{v});
            end
        end

        function slurmGraph(tc)
            p = base_parameters(tc.TmpDir, 'slurm');
            p.simulation.uncertainty_fov = 'partial';
            out = uncertainty_pipeline(p);
            jobs = recorded();
            tc.verifyNumElements(jobs, 8);
            tc.verifyEqual(sort(out.all), sort(cellfun(@(j) j.id, jobs)));
            name = cellfun(@(j) j.p.hpc.job_name, jobs, 'UniformOutput', false);
            tc.verifyNumElements(unique(name), 8, 'job names are unique');
            s1  = jobs{contains(name, 'u1-preproc')};
            ref = jobs{contains(name, 'u7-sim-default_fov')};
            rep = jobs{contains(name, 'u8-report')};
            sims = jobs(contains(name, '-sim-'));
            tc.verifyNumElements(sims, 6);
            for k = 1:numel(sims)
                tc.verifyEqual(sims{k}.p.hpc.depend_job_id, s1.id, 'simulations wait for stage 1');
            end
            tc.verifyEqual(sort(rep.p.hpc.depend_job_ids), sort(cellfun(@(j) j.id, sims)), ...
                'the report waits for all six simulations');
            tc.verifyEqual(rep.p.uncertainty.fov_reference_affix, ref.p.io.output_affix);
        end

        function configModeIsUnchanged(tc)
            % Negative control: without 'partial', no extra run and the
            % configured FOV reaches every variant untouched.
            for mode = {'', 'config'}
                setappdata(0, 'prestus_test_jobs', {});
                p = base_parameters(tc.TmpDir, 'matlab');
                if ~isempty(mode{1}), p.simulation.uncertainty_fov = mode{1}; end
                p.grid.acoustic_fov_length_mm   = 110;
                p.grid.acoustic_fov_diameter_mm = 70;
                uncertainty_pipeline(p);
                jobs = recorded();
                tc.verifyNumElements(jobs, 7);
                for k = 2:6
                    tc.verifyEqual(jobs{k}.p.grid.acoustic_fov_length_mm, 110);
                    tc.verifyEqual(jobs{k}.p.grid.acoustic_fov_diameter_mm, 70);
                end
                tc.verifyFalse(isfield(jobs{7}.p.uncertainty, 'fov_reference_affix'));
            end
        end

        function customReferenceAffix(tc)
            p = base_parameters(tc.TmpDir, 'matlab');
            p.simulation.uncertainty_fov = 'partial';
            options.affixes = struct('default', '_a', 'temp_high', '_b', 'temp_low', '_c', ...
                'trans_high', '_d', 'trans_low', '_e', 'default_fov', '_ref');
            uncertainty_pipeline(p, options);
            jobs = recorded();
            tc.verifyEqual(jobs{7}.p.io.output_affix, '_ref');
            tc.verifyEqual(jobs{8}.p.uncertainty.fov_reference_affix, '_ref');
        end

        function unsupportedCombinationsError(tc)
            p = base_parameters(tc.TmpDir, 'matlab');
            p.simulation.uncertainty_fov = 'partial';
            q = p; q.transducer(1).target_isppa_wcm2 = [10 30];
            tc.verifyError(@() uncertainty_pipeline(q), 'uncertainty_pipeline:fovNested');
            q = p; q.simulation.transducer_coupling = 'async';       % async needs two stances
            q.transducer(2) = q.transducer(1);
            q.transducer(2).trans_pos = q.transducer(1).trans_pos + [4 0 0];
            tc.verifyError(@() uncertainty_pipeline(q), 'uncertainty_pipeline:fovNested');
            options.sequential_configs.config_2 = p;
            tc.verifyError(@() uncertainty_pipeline(p, options), 'uncertainty_pipeline:fovSequential');
            q = p; q.simulation.uncertainty_fov = 'full';
            tc.verifyError(@() uncertainty_pipeline(q), 'uncertainty_pipeline:fovMode');
            tc.verifyEmpty(recorded(), 'nothing is run or submitted before the error');
        end

        % ---- report ------------------------------------------------------

        function reportShowsReliableBoundsOnly(tc)
            p = base_parameters(tc.TmpDir, 'matlab');
            p = resolve_io_dirs(p);
            out_dir = p.io.dir_output;
            if ~isfolder(out_dir), mkdir(out_dir); end
            [full, fov] = default_tables();
            variants = uncertainty_variants();
            affixes  = struct();
            csv = @(affix) fullfile(out_dir, sprintf('sub-%03d_%s%s.csv', p.subject_id, p.simulation.medium, affix));
            for v = 1:numel(variants)
                affixes.(variants(v).name) = variants(v).desc;
                if strcmp(variants(v).name, 'default')
                    writetable(full, csv(variants(v).desc));
                else
                    t = fov; t.Isppa_brain = 8 + v; t.MI_brain = 0.1 * v;   % this variant's values
                    writetable(t, csv(variants(v).desc));
                end
            end
            writetable(fov, csv('_desc-defaultfov'));
            p.uncertainty.fov_reference_affix = '_desc-defaultfov';
            p.uncertainty.report_suffix = '';
            report = generate_uncertainty_report(p, affixes);
            tc.assertTrue(isfile(report), 'report written');
            html = fileread(report);
            tc.verifyTrue(contains(html, 'Partial-FOV Bounds'));
            tc.verifyTrue(contains(html, 'not reliable in the partial FOV'));
            tc.verifyTrue(contains(html, 'title="not reliable in the partial FOV">n/r</td>'), ...
                'range table marks the bounds of an unreliable metric');
            tc.verifyTrue(contains(html, 'within 5&#8201;% of the whole-grid value'), ...
                'Methods text states the criterion');
            tc.verifyFalse(contains(html, 'rescal'), 'nothing is rescaled');

            mm_file = fullfile(out_dir, sprintf('sub-%03d_%s_desc-uncertainty_fovmismatch.csv', ...
                p.subject_id, p.simulation.medium));
            tc.assertTrue(isfile(mm_file), 'comparison table written');
            mm = readtable(mm_file);
            tc.verifyFalse(ismember('factor', mm.Properties.VariableNames));
            ok  = strcmp(mm.metric, 'Isppa_brain');
            bad = strcmp(mm.metric, 'MI_brain');
            tc.verifyTrue(logical(mm.reliable(ok)));
            tc.verifyFalse(logical(mm.reliable(bad)));
            for v = 2:numel(variants)
                % simulated values of every bound variant, also the unreliable ones
                tc.verifyEqual(mm.(variants(v).name)(ok), 8 + v, 'AbsTol', 1e-9);
                tc.verifyEqual(mm.(variants(v).name)(bad), 0.1 * v, 'AbsTol', 1e-9);
                % the reliable bound is shown as simulated
                tc.verifyTrue(contains(html, sprintf('<td>%.4g</td>', 8 + v)), variants(v).name);
            end
            % every unreliable metric loses its bounds, not only the first listed
            % (MI_brain is the second): its bullet row shows no range
            tc.verifyFalse(contains(html, '0.5 <span class="u">('), 'MI (brain) bullet shows a range');
            tc.verifyTrue(contains(html, '0.5 <span class="u">'), 'MI (brain) bullet shows the default');
            % the variant CSVs keep their simulated values
            t = readtable(csv(variants(2).desc));
            tc.verifyEqual(t.Isppa_brain, 10, 'AbsTol', 1e-9);

            % Negative control: without the reference affix every bound is shown
            p.uncertainty = rmfield(p.uncertainty, 'fov_reference_affix');
            delete(mm_file);
            html = fileread(generate_uncertainty_report(p, affixes));
            tc.verifyFalse(contains(html, 'Partial-FOV Bounds'));
            tc.verifyFalse(contains(html, 'not reliable in the partial FOV'));
            tc.verifyFalse(isfile(mm_file));
            tc.verifyFalse(contains(html, 'within 5&#8201;% of the whole-grid value'));

            % The bounds' data set: header row, Methods text, and references
            src = uncertainty_bounds_source();
            tc.verifyTrue(contains(html, ['ITRUSST bounds from ' src.name]), 'header names the release');
            tc.verifyTrue(contains(html, src.url), 'header and Methods give the DOI');
            tc.verifyTrue(contains(html, 'id="methods-text"') && contains(html, 'Uncertainty analysis.'));
            tc.verifyTrue(contains(html, src.dataset_html), 'data set in the references');
            tc.verifyTrue(contains(html, src.paper_html), 'paper in the references');
            tc.verifyTrue(contains(html, 'Kosciessa et al., 2026a') && contains(html, 'Kosciessa et al., 2026b'));
            tc.verifyFalse(contains(html, 'were edited'), 'unchanged bounds');
            % edited bounds are stated in the header and the Methods text
            p.simulation.uncertainty_overrides = struct('temp_high', struct('brain', struct('sound_speed', 1560)));
            html = fileread(generate_uncertainty_report(p, affixes));
            tc.verifyTrue(contains(html, 'The following bound values were edited: Temp-H brain.sound_speed = 1560'));
            tc.verifyTrue(contains(html, 'no longer bracket the ITRUSST bounds'));
        end

        function reportWithoutReferenceShowsNoBounds(tc)
            % The default medium's partial-FOV run is missing: nothing can be
            % checked, so no bound is shown
            p = base_parameters(tc.TmpDir, 'matlab');
            p = resolve_io_dirs(p);
            if ~isfolder(p.io.dir_output), mkdir(p.io.dir_output); end
            [full, fov] = default_tables();
            variants = uncertainty_variants();
            affixes  = struct();
            for v = 1:numel(variants)
                affixes.(variants(v).name) = variants(v).desc;
                t = full;
                if ~strcmp(variants(v).name, 'default'); t = fov; end
                writetable(t, fullfile(p.io.dir_output, sprintf('sub-%03d_%s%s.csv', ...
                    p.subject_id, p.simulation.medium, variants(v).desc)));
            end
            p.uncertainty.fov_reference_affix = '_desc-defaultfov';   % its CSV does not exist
            p.uncertainty.report_suffix = '';
            html = fileread(generate_uncertainty_report(p, affixes));
            tc.verifyTrue(contains(html, 'no metric could be checked'));
            tc.verifyTrue(contains(html, 'title="not reliable in the partial FOV">n/r</td>'));
        end

    end
end

% =========================================================================

function [full, fov] = default_tables()
% Metrics of the default medium on the whole grid and in the partial FOV:
% within 5 % (Isppa_brain -3 %, riseT_brain -4 %, Psptp_aircav +4.5 %, maxT
% equal), beyond it (MI_brain, CEM43_brain, target metrics; maxT_brain -0.5 %
% as a value, -20 % as a rise), and geometry (focal distance -1.7 %, a grid index).
    % Ptp_target comes first, so MI_brain is not the first unreliable metric
    full = table(1, 1.8e5, 10, 0.5, 1.0, 38.0, 38.0, 38.2, 0.02, 60, 1.1, 4.0e5, 217, ...
        'VariableNames', {'subject_id', 'Ptp_target', 'Isppa_brain', 'MI_brain', 'riseT_brain', 'maxT_brain', ...
                          'maxT_skull', 'maxT', 'CEM43_brain', 'real_focal_distance_bowl_mm', ...
                          'Ipa_target', 'Psptp_aircav', 'Ix_brain_vox'});
    fov = full;
    fov.Isppa_brain = 9.7;  fov.MI_brain = 0.4;  fov.riseT_brain = 0.96;
    fov.maxT_brain  = 37.8; fov.maxT_skull = 37.0; fov.maxT = 38.2;
    fov.CEM43_brain = 0.01; fov.real_focal_distance_bowl_mm = 59;
    fov.Ipa_target  = 0.94; fov.Ptp_target = 1.66e5; fov.Psptp_aircav = 4.18e5;
    fov.Ix_brain_vox = 70;
end

function p = base_parameters(tmp, platform)
    p = make_minimal_parameters(fullfile(tmp, 'sims'));
    p.platform = platform;
    p.simulation.medium      = 'layered';
    p.simulation.uncertainty = true;
    p.simulation.transducer_coupling = 'coherent';
    p.modules.run_heating_sims     = 1;
    p.modules.run_thermal_analysis = 1;
    p.transducer(1).target_isppa_wcm2 = 30;
end

function write_recorders(stub_dir)
% Recorders for the two entry points UNCERTAINTY_PIPELINE calls per stage.
    write_lines(fullfile(stub_dir, 'prestus_pipeline_start.m'), { ...
        'function [job_id, jobs] = prestus_pipeline_start(parameters, options) %#ok<INUSD>'
        '    job_id = record_test_job(parameters);'
        '    jobs = struct();'
        'end'});
    write_lines(fullfile(stub_dir, 'prestus_pipeline.m'), { ...
        'function prestus_pipeline(parameters, options) %#ok<INUSD>'
        '    record_test_job(parameters);'
        'end'});
    write_lines(fullfile(stub_dir, 'record_test_job.m'), { ...
        'function id = record_test_job(p)'
        '    jobs = getappdata(0, ''prestus_test_jobs'');'
        '    id = 1000 + numel(jobs);'
        '    j.id = id;'
        '    j.p = p;'
        '    jobs{end+1} = j;'
        '    setappdata(0, ''prestus_test_jobs'', jobs);'
        'end'});
end

function write_lines(file, lines)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', lines{:});
    fclose(fid);
end

function jobs = recorded()
    jobs = getappdata(0, 'prestus_test_jobs');
end

function rmpath_safe(d)
    if contains(path, d)
        rmpath(d);
    end
end

function rmappdata_safe()
    if isappdata(0, 'prestus_test_jobs')
        rmappdata(0, 'prestus_test_jobs');
    end
end
