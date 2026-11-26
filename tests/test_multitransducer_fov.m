classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_multitransducer_fov < matlab.unittest.TestCase
% TEST_MULTITRANSDUCER_FOV  Partial acoustic FOV and field combination with several transducers
%
%   acoustic_grid_fov       - coherent coupling: the FOV box holds every beam and
%                             every transducer moves into FOV voxels
%   fov_restore_transducers - all transducers return to full-grid voxels
%   combine_async_intensity - FOV caches on a shared grid, mixed FOV/full-grid
%                             caches, and FOV caches on different grids
%   superpose_complex_fields - coherent / incoherent / max combination of
%                             complex fields, FOV back-projection, checks
%   p_complex phase reference - the t0 correction used by acoustic_wrapper
%
%   Run with:   results = runtests('tests/test_multitransducer_fov.m');

    methods (Test, TestTags = {'fov'})

        function test_single_transducer_box_unchanged(tc)
            % One transducer: lateral box centred on the focus, axial from the transducer
            p = fov_params(1);
            [pf, ~, ~, t_fov, f_fov, off] = run_fov(p);
            % lateral: focus 29 +- 10 mm; axial: from 8 voxels behind the transducer
            % (clamped at the grid edge) to 40 mm beyond it
            tc.verifyEqual(off, [20 20 1]);
            tc.verifyEqual(pf.grid.dims, [21 21 45]);
            tc.verifyEqual(t_fov, [11 11 5]);
            tc.verifyEqual(f_fov, [11 11 40]);
        end

        function test_oblique_single_beam_keeps_transducer(tc)
            % One transducer whose beam is far off the grid z axis (an async sub-run
            % on a grid aligned to another transducer): the box must follow its beam
            p = fov_params(1);
            p.transducer(1).trans_pos = [3 30 20];
            p.transducer(1).focus_pos = [30 30 40];          % ~53 deg off z
            [pf, ~, ~, t_fov, f_fov, off] = run_fov(p);
            tc.verifyLessThanOrEqual(off(1), 3);
            tc.verifyEqual(t_fov, [3 30 20] - off + 1);
            tc.verifyEqual(f_fov, [30 30 40] - off + 1);
            tc.verifyTrue(all(t_fov >= 1 & t_fov <= pf.grid.dims));
        end

        function test_box_holds_source_spread_behind_transducer(tc)
            % The source is spread over voxels behind the bowl apex: the box keeps 8 of them
            p = fov_params(1);
            p.transducer(1).trans_pos = [30 30 20];
            [~, ~, ~, t_fov] = run_fov(p);
            tc.verifyEqual(t_fov(3), 9);
        end

        function test_ras_plus_oblique_beam_keeps_transducer(tc)
            % ras_plus grid (no rotation): an oblique beam gets the beam-axis box too,
            % not a grid-aligned box centred on the focus that cuts off the bowl
            p = fov_params(1);
            p.grid.mode = 'ras_plus';
            p.transducer(1).trans_pos = [8 40 20];
            p.transducer(1).focus_pos = [40 25 30];          % ~30 deg off the x axis
            [pf, ~, ~, t_fov, f_fov] = run_fov(p);
            tc.verifyTrue(all(t_fov >= 1 & t_fov <= pf.grid.dims));
            tc.verifyTrue(all(f_fov >= 1 & f_fov <= pf.grid.dims));
        end

        function test_opposed_transducers_share_box(tc)
            % Two opposed transducers: the box spans both, both move into it
            p = fov_params(2);
            p.transducer(2).trans_pos = [30 30 75];
            p.transducer(2).focus_pos = [30 30 42];
            [pf, ~, ~, ~, ~, off] = run_fov(p);
            tc.verifyLessThanOrEqual(off(3), 5);
            tc.verifyGreaterThanOrEqual(off(3) + pf.grid.dims(3) - 1, 75);
            for ti = 1:2
                for key = {'trans_pos', 'focus_pos'}
                    tc.verifyEqual(pf.transducer(ti).(key{1}), ...
                        p.transducer(ti).(key{1}) - off + 1, ...
                        sprintf('transducer %d %s', ti, key{1}));
                end
            end
        end

        function test_angled_transducer_widens_box(tc)
            % Second beam along x: the box must extend in x to its transducer
            p = fov_params(2);
            p.transducer(2).trans_pos = [3 30 40];
            p.transducer(2).focus_pos = [30 30 40];
            [pf, ~, ~, ~, ~, off] = run_fov(p);
            tc.verifyLessThanOrEqual(off(1), 3);
            t2 = pf.transducer(2).trans_pos;
            tc.verifyTrue(all(t2 >= 1 & t2 <= pf.grid.dims));
            tc.verifyEqual(t2, [3 30 40] - off + 1);
        end

        function test_per_transducer_auto_length(tc)
            % 'auto' length resolved per transducer: the deeper focus of T2 is covered
            p = fov_params(2);
            p.grid.acoustic_fov_length_mm = 'auto';
            p.grid.z_beyond_focus_mm = 5;
            p.transducer(2).trans_pos = [30 30 78];
            p.transducer(2).focus_pos = [30 30 20];   % 58 mm deep vs 35 mm for T1
            [p, has_fov] = resolve_acoustic_fov_params(p, p.transducer(1).trans_pos, ...
                p.transducer(1).focus_pos);
            tc.verifyTrue(has_fov);
            tc.verifyEqual(p.state.acoustic_fov_per_tx.length_mm, [40 63], 'AbsTol', 1e-9);
            [pf, ~, ~, ~, ~, off] = run_fov(p);
            tc.verifyLessThanOrEqual(off(3), 78 - 63);
            tc.verifyEqual(pf.transducer(2).focus_pos, [30 30 20] - off + 1);
        end

        function test_restore_all_transducers(tc)
            p = fov_params(2);
            p.transducer(2).trans_pos = [30 30 75];
            p.transducer(2).focus_pos = [30 30 42];
            [pf, ~, ~, ~, ~, off] = run_fov(p);
            st.trans_pos_full = p.transducer(1).trans_pos;
            st.focus_pos_full = p.transducer(1).focus_pos;
            st.transducer_pos_full = struct('trans_pos', {p.transducer.trans_pos}, ...
                                            'focus_pos', {p.transducer.focus_pos});
            tc.verifyNotEqual(off, [1 1 1]);
            pr = fov_restore_transducers(pf, st);
            tc.verifyEqual(pr.transducer(2).trans_pos, [30 30 75]);
            tc.verifyEqual(pr.transducer(2).focus_pos, [30 30 42]);
            tc.verifyEqual(pr.transducer(1).focus_pos, p.transducer(1).focus_pos);
        end
    end

    methods (Test, TestTags = {'async_combine'})

        function test_combine_fov_shared_grid(tc)
            % Two FOV caches on one full grid: max/sum of back-projected fields
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            full = [12 12 12];
            f1 = write_cache(fullfile(d, 'a.mat'), 2 * ones(4, 4, 4), [2 2 2], full);
            f2 = write_cache(fullfile(d, 'b.mat'), 3 * ones(4, 4, 4), [4 4 4], full);
            out = fullfile(d, 'c.mat');
            evalc('combine_async_intensity({f1, f2}, out);');
            s = load(out, 'sensor_data', 'acoustic_provenance', 'kgrid', 'acoustic_grid_dims');
            tc.verifySize(s.sensor_data.p_max_async, full);
            % grid metadata describe the full grid the combined field is on
            tc.verifyEqual(s.acoustic_grid_dims, full);
            tc.verifyEqual([s.kgrid.Nx, s.kgrid.Ny, s.kgrid.Nz], full);
            tc.verifyEqual([s.kgrid.Nt, s.kgrid.dt], [10, 1e-7]);
            tc.verifyEqual(s.sensor_data.p_max_async(5, 5, 5), 3, 'AbsTol', 1e-12);   % overlap
            tc.verifyEqual(s.sensor_data.p_max_async(2, 2, 2), 2, 'AbsTol', 1e-12);
            tc.verifyEqual(s.sensor_data.p_max_all(5, 5, 5), sqrt(13), 'AbsTol', 1e-12);
            tc.verifyEqual(s.sensor_data.p_max_all(10, 10, 10), 0);
            tc.verifyEmpty(s.acoustic_provenance.fov_offset_ac);
        end

        function test_combine_mixed_fov_and_full(tc)
            % An FOV cache and a full-grid cache on the same grid combine
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            full = [8 8 8];
            f1 = write_cache(fullfile(d, 'a.mat'), ones(full), [], []);
            f2 = write_cache(fullfile(d, 'b.mat'), 2 * ones(3, 3, 3), [3 3 3], full);
            out = fullfile(d, 'c.mat');
            evalc('combine_async_intensity({f1, f2}, out);');
            s = load(out, 'sensor_data');
            tc.verifyEqual(s.sensor_data.p_max_async(4, 4, 4), 2, 'AbsTol', 1e-12);
            tc.verifyEqual(s.sensor_data.p_max_async(1, 1, 1), 1, 'AbsTol', 1e-12);
        end

        function test_combine_fov_different_grids(tc)
            % FOV caches on different full grids (per_transducer mode) are remapped
            % onto the reference grid instead of erroring
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            f1 = write_cache(fullfile(d, 'a.mat'), ones(4, 4, 4), [3 3 3], [10 10 10]);
            f2 = write_cache(fullfile(d, 'b.mat'), ones(4, 4, 4), [3 3 3], [12 12 12]);
            out = fullfile(d, 'c.mat');
            evalc('combine_async_intensity({f1, f2}, out);');
            s = load(out, 'sensor_data');
            tc.verifySize(s.sensor_data.p_max_async, [10 10 10]);
            tc.verifyGreaterThan(nnz(s.sensor_data.p_max_async), 0);
        end

        function test_combine_firing_group(tc)
            % Transducers 1 and 2 fire together (complex sum), transducer 3 on its own
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            full = [6 6 6];
            for phase = [1, -1]                      % constructive, destructive
                f1 = write_cache(fullfile(d, 'a_results.mat'), ones(full), [], []);
                write_pc(fullfile(d, 'a_p_complex.mat'), ones(full), [], [], 3e5);
                f2 = write_cache(fullfile(d, 'b_results.mat'), ones(full), [], []);
                write_pc(fullfile(d, 'b_p_complex.mat'), phase * ones(full), [], [], 3e5);
                f3 = write_cache(fullfile(d, 'c_results.mat'), 1.5 * ones(full), [], []);
                out = fullfile(d, 'g.mat');
                evalc('combine_async_intensity({f1, f2, f3}, out, [], ''async'', [1 1 2]);');
                s = load(out, 'sensor_data', 'acoustic_provenance');
                group_amp = abs(1 + phase);          % 2 or 0
                tc.verifyEqual(s.sensor_data.p_max_async(3, 3, 3), max(group_amp, 1.5), 'AbsTol', 1e-12);
                tc.verifyEqual(s.sensor_data.p_min_async(3, 3, 3), -max(group_amp, 1.5), 'AbsTol', 1e-12);
                tc.verifyEqual(s.sensor_data.p_max_all(3, 3, 3), sqrt(group_amp^2 + 1.5^2), 'AbsTol', 1e-12);
                tc.verifyEqual(double(s.sensor_data.p_intensity_equiv(3, 3, 3)), max(group_amp, 1.5), ...
                    'AbsTol', 1e-6);
                tc.verifySize(s.sensor_data.p_async_tx, [full, 2]);   % one source per group
                tc.verifyEqual(double(s.sensor_data.p_async_tx(3, 3, 3, 1)), group_amp, 'AbsTol', 1e-6);
                tc.verifyEqual(double(s.sensor_data.p_async_tx(3, 3, 3, 2)), 1.5, 'AbsTol', 1e-6);
                tc.verifyEqual(s.sensor_data.p_async_source_tx, [1 3]);
                tc.verifyEqual(s.acoustic_provenance.combination_mode, 'async_dual_field_grouped');
                tc.verifyEqual(s.acoustic_provenance.combination_groups, [1 1 2]);
            end
        end

        function test_combine_shared_field(tc)
            % A stance used twice (T1 and T3) reads one field; each entry stays its own
            % heat source, scaled to its own target
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            full = [6 6 6];
            f1 = write_cache(fullfile(d, 'a_results.mat'), ones(full), [], []);
            f2 = write_cache(fullfile(d, 'b_results.mat'), 2 * ones(full), [], []);
            out = fullfile(d, 'c.mat');
            evalc('combine_async_intensity({f1, f2, f1}, out, [], ''async'', [], [0.02 0.02 0.03]);');
            s = load(out, 'sensor_data', 'acoustic_provenance');
            tc.verifySize(s.sensor_data.p_async_tx, [full, 3]);
            tc.verifyEqual(s.sensor_data.p_async_tx(:, :, :, 3), s.sensor_data.p_async_tx(:, :, :, 1));
            tc.verifyEqual(s.sensor_data.p_max_all(3, 3, 3), sqrt(1 + 4 + 1), 'AbsTol', 1e-12);
            tc.verifyEqual(s.acoustic_provenance.combined_from, {f1; f2; f1});
        end

        function test_combine_without_groups_unchanged(tc)
            % Negative control: no groups writes no group fields and keeps one source per transducer
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            full = [6 6 6];
            f1 = write_cache(fullfile(d, 'a_results.mat'), ones(full), [], []);
            f2 = write_cache(fullfile(d, 'b_results.mat'), 2 * ones(full), [], []);
            out = fullfile(d, 'c.mat');
            evalc('combine_async_intensity({f1, f2}, out);');
            s = load(out, 'sensor_data', 'acoustic_provenance');
            tc.verifySize(s.sensor_data.p_async_tx, [full, 2]);
            tc.verifyFalse(isfield(s.sensor_data, 'p_async_source_tx'));
            tc.verifyFalse(isfield(s.sensor_data, 'p_intensity_equiv'));
            tc.verifyEqual(s.acoustic_provenance.combination_mode, 'async_dual_field');
        end

        function test_combine_group_other_grid_needs_affine(tc)
            % negative control: a complex field on another grid without a recoverable
            % grid-to-grid affine (no planimg sidecar) is not remapped
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            f1 = write_cache(fullfile(d, 'a_results.mat'), ones(6, 6, 6), [], []);
            write_pc(fullfile(d, 'a_p_complex.mat'), ones(6, 6, 6), [], [], 3e5);
            f2 = write_cache(fullfile(d, 'b_results.mat'), ones(8, 8, 8), [], []);
            write_pc(fullfile(d, 'b_p_complex.mat'), ones(8, 8, 8), [], [], 3e5);
            out = fullfile(d, 'g.mat');
            tc.verifyError(@() combine_async_intensity({f1, f2}, out, [], 'async', [1 1]), ...
                'combine_async_intensity:complexNeedsAffine');
        end

        function test_combine_group_remapped_from_other_grid(tc)
            % One plane wave simulated on the reference grid and on a grid shifted by
            % one voxel (per_transducer layout): remapped with the carrier removed, the
            % coherent sum is twice the wave at 6 points per wavelength
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            f = 1500 / (6 * 1e-3);                       % 6 PPW at 1 mm in water
            k0 = 2 * pi / 6;
            [~, ~, z1] = ndgrid(1:10, 1:10, 1:20);
            [~, ~, z2] = ndgrid(1:10, 1:10, 1:22);
            P1 = exp(-1i * k0 * z1);                     % world z = voxel z
            P2 = exp(-1i * k0 * (z2 - 1));               % world z = voxel z - 1
            f1 = write_cache_affine(d, 'a', abs(P1), eye(4));
            write_pc(fullfile(d, 'a_p_complex.mat'), P1, [], [], f);
            A2 = eye(4); A2(4, 3) = -1;
            f2 = write_cache_affine(d, 'b', abs(P2), A2);
            write_pc(fullfile(d, 'b_p_complex.mat'), P2, [], [], f);
            out = fullfile(d, 'g.mat');
            evalc('combine_async_intensity({f1, f2}, out, [], ''async'', [1 1]);');
            s = load(out, 'sensor_data');
            inner = s.sensor_data.p_max_async(3:8, 3:8, 3:18);
            tc.verifyEqual(double(inner), 2 * ones(size(inner)), 'AbsTol', 1e-6);
        end

        function test_combine_overlap_pair(tc)
            % Two transducers at one frequency whose pulses partly overlap: the
            % interference A + iB = 2 P_a conj(P_b) is stored for the thermal stage, and
            % the peak pressure is |P_a + P_b e^(i theta)| over the phases that occur
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            full = [5 5 5];
            f1 = write_cache(fullfile(d, 'a_results.mat'), ones(full), [], []);
            write_pc(fullfile(d, 'a_p_complex.mat'), ones(full), [], [], 3e5);
            f2 = write_cache(fullfile(d, 'b_results.mat'), ones(full), [], []);
            write_pc(fullfile(d, 'b_p_complex.mat'), 1i * ones(full), [], [], 3e5);
            out = fullfile(d, 'o.mat');
            evalc(['combine_async_intensity({f1, f2}, out, [], ''async'', [1 2], [], ' ...
                   'OverlapGroups=[1 2], OverlapFreqs=3e5, OverlapThetas={0});']);
            s = load(out, 'sensor_data', 'acoustic_provenance');
            tc.verifySize(s.sensor_data.p_async_cross, [full, 1, 2]);
            tc.verifyEqual(double(s.sensor_data.p_async_cross(3, 3, 3, 1, 1)), 0, 'AbsTol', 1e-6);
            tc.verifyEqual(double(s.sensor_data.p_async_cross(3, 3, 3, 1, 2)), -2, 'AbsTol', 1e-6);
            tc.verifyEqual(s.sensor_data.p_async_cross_pairs, [1 2]);
            tc.verifyEqual(s.sensor_data.p_max_async(3, 3, 3), sqrt(2), 'AbsTol', 1e-9);
            tc.verifyEqual(double(s.sensor_data.p_intensity_equiv(3, 3, 3)), sqrt(2), 'AbsTol', 1e-6);
            tc.verifyEqual(s.acoustic_provenance.combination_overlap.groups, [1 2]);
            % burst phase -pi/2 aligns the two fields: peak 2
            evalc(['combine_async_intensity({f1, f2}, out, [], ''async'', [1 2], [], ' ...
                   'OverlapGroups=[1 2], OverlapFreqs=3e5, OverlapThetas={-pi/2});']);
            s = load(out, 'sensor_data');
            tc.verifyEqual(s.sensor_data.p_max_async(3, 3, 3), 2, 'AbsTol', 1e-9);
            % pulse-average weights (THERMAL_OVERLAP_TERMS): equal pulses overlapping by half
            % of the combined pulse (wa = wb = 2/3, wab = 1/3). The peak stays 2 (MI), but the
            % pulse average is 2/3 + 2/3 + 1/3 * 2 = 2 intensity units, sqrt(2) in pressure:
            % between one pulse alone (1) and the coherent peak (2)
            w = struct('wa', 2/3, 'wb', 2/3, 'wab', 1/3); %#ok<NASGU>
            evalc(['combine_async_intensity({f1, f2}, out, [], ''async'', [1 2], [], ' ...
                   'OverlapGroups=[1 2], OverlapFreqs=3e5, OverlapThetas={-pi/2}, OverlapWeights=w);']);
            s = load(out, 'sensor_data', 'acoustic_provenance');
            tc.verifyEqual(s.sensor_data.p_max_async(3, 3, 3), 2, 'AbsTol', 1e-9);
            tc.verifyEqual(double(s.sensor_data.p_intensity_equiv(3, 3, 3)), sqrt(2), 'AbsTol', 1e-6);
            tc.verifyEqual(s.acoustic_provenance.combination_overlap.weights.wab, 1/3, 'AbsTol', 1e-12);
            % negative control: without the pair, the fields do not interfere
            evalc('combine_async_intensity({f1, f2}, out, [], ''async'', [1 2]);');
            s = load(out, 'sensor_data');
            tc.verifyFalse(isfield(s.sensor_data, 'p_async_cross'));
            tc.verifyEqual(s.sensor_data.p_max_async(3, 3, 3), 1, 'AbsTol', 1e-9);
        end
    end

    methods (Test, TestTags = {'p_complex'})

        function test_superpose_coherent_incoherent_max(tc)
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            full = [10 10 10];
            f1 = write_pc(fullfile(d, 'p1.mat'), ones(4, 4, 4), [2 2 2], full, 3e5);
            f2 = write_pc(fullfile(d, 'p2.mat'), -ones(4, 4, 4), [4 4 4], full, 3e5);
            out = superpose_complex_fields({f1, f2});
            tc.verifySize(out.p_coherent, full);
            tc.verifyEqual(out.p_coherent(5, 5, 5), 0, 'AbsTol', 1e-12);       % destructive
            tc.verifyEqual(out.p_incoherent(5, 5, 5), sqrt(2), 'AbsTol', 1e-12);
            tc.verifyEqual(out.p_max(5, 5, 5), 1, 'AbsTol', 1e-12);
            tc.verifyEqual(out.p_coherent(2, 2, 2), 1, 'AbsTol', 1e-12);       % T1 only
            tc.verifyEqual(out.coverage(5, 5, 5), uint8(2));
            tc.verifyEqual(out.coverage(1, 1, 1), uint8(0));
            tc.verifyEqual(out.freq_hz, 3e5);

            flipped = superpose_complex_fields({f1, f2}, Weights=[1, -1]);
            tc.verifyEqual(flipped.p_coherent(5, 5, 5), 2, 'AbsTol', 1e-12);   % constructive
            scaled = superpose_complex_fields({f1, f2}, Scale=[2, 1]);
            tc.verifyEqual(scaled.p_coherent(5, 5, 5), 1, 'AbsTol', 1e-12);
        end

        function test_superpose_rejects_bad_inputs(tc)
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            a = write_pc(fullfile(d, 'a.mat'), ones(3, 3, 3), [], [], 3e5);
            b = write_pc(fullfile(d, 'b.mat'), ones(4, 4, 4), [], [], 3e5);
            c = write_pc(fullfile(d, 'c.mat'), ones(3, 3, 3), [], [], 5e5);
            p_complex = complex(ones(3, 3, 3)); %#ok<NASGU>
            legacy = fullfile(d, 'legacy.mat');
            save(legacy, 'p_complex');
            tc.verifyError(@() superpose_complex_fields({a, b}), 'superpose_complex_fields:gridMismatch');
            tc.verifyError(@() superpose_complex_fields({a, c}), 'superpose_complex_fields:frequencyMismatch');
            tc.verifyError(@() superpose_complex_fields({a, legacy}), ...
                'superpose_complex_fields:mixedPhaseReference');
            tc.verifyWarning(@() superpose_complex_fields({legacy, legacy}), ...
                'superpose_complex_fields:legacyPhaseReference');
        end

        function test_phase_reference_t0(tc)
            % The correction acoustic_wrapper applies: the phase extractAmpPhase
            % returns for a window starting at t0, minus 2*pi*f*t0, is the phase of
            % the signal at t = 0 — whatever t0 and dt are.
            f = 3e5; phi = 0.7;
            for dt = [1.9e-7, 2.3e-7]
                n_per = round(1 / (f * dt));
                dt = 1 / (f * n_per); %#ok<FXSET> integer samples per period
                t0 = 37 * n_per * dt + 5 * dt;
                t  = t0 + (0:3 * n_per - 1) * dt;
                x  = cos(2 * pi * f * t + phi);
                [~, ph] = extractAmpPhase(x, 1 / dt, f, 'Dim', 2);
                tc.verifyEqual(angle(exp(1i * (ph - 2 * pi * f * t0))), phi, 'AbsTol', 0.02);
            end
        end
    end
end

% -------------------------------------------------------------------------
function p = fov_params(n_tx)
p.grid.dims = [60 60 80];
p.grid.resolution_mm = 1;
p.grid.acoustic_fov_diameter_mm = 20;
p.grid.acoustic_fov_length_mm   = 40;
p.transducer = struct('trans_pos', [30 30 5], 'focus_pos', [30 30 40], 'freq_hz', 3e5);
for ti = 2:n_tx
    p.transducer(ti) = p.transducer(1);
end
end

function [pf, km, mm, t_fov, f_fov, off] = run_fov(p)
km.sound_speed = 1500 * ones(p.grid.dims);
masks = zeros(p.grid.dims, 'uint8');
[pf, km, mm, t_fov, f_fov, off] = acoustic_grid_fov(p, km, masks, ...
    p.transducer(1).trans_pos, p.transducer(1).focus_pos);
end

function f = write_cache(f, p, offset, full)
% Minimal acoustic cache as combine_async_intensity reads it (no planimg: no affine).
sensor_data.p_max_all = p;
sensor_data.p_min_all = -p;
kgrid = kWaveGrid(size(p, 1), 1e-3, size(p, 2), 1e-3, size(p, 3), 1e-3);   % the simulated (cropped) grid
kgrid.setTime(10, 1e-7);
kwave_medium = struct('sound_speed', 1500); %#ok<NASGU>
acoustic_provenance = struct();
if ~isempty(offset)
    acoustic_provenance.fov_offset_ac = offset;
    acoustic_provenance.full_ac_dims  = full;
end
acoustic_info.parameters.transducer = struct('target_isppa_wcm2', NaN); %#ok<STRNU>
save(f, 'sensor_data', 'kgrid', 'kwave_medium', 'acoustic_provenance', 'acoustic_info');
end

function f = write_cache_affine(d, name, p, A)
% Acoustic cache with a planimg sidecar (sim voxel -> world = A), as
% resolve_affine_remap reads it; beam along z
f = write_cache(fullfile(d, [name, '_results.mat']), p, [], []);
s = load(f);
s.acoustic_info.parameters = struct('subject_id', 1, 'simulation', struct('medium', 'layered'), ...
    'io', struct('dir_cache', d, 'preproc_affix', ['_', name]), ...
    'transducer', struct('target_isppa_wcm2', NaN, 'trans_pos', [5 5 1], 'focus_pos', [5 5 15], ...
                         'freq_hz', 250e3));
save(f, '-struct', 's');
planimg = struct('inv_transf', A, 't1_header', struct('Transform', struct('T', eye(4)))); %#ok<NASGU>
save(fullfile(d, sprintf('sub-001_layered_planimg_%s.mat', name)), 'planimg');
end

function f = write_pc(f, p, offset, full, freq)
p_complex = complex(p); %#ok<NASGU>
p_complex_info = struct('phase_reference', 'simulation_t0', 'freq_hz', freq, ...
    'record_t0_s', 0, 'dt_s', 1e-7, 'drive_level', 'simulated', 'grid_dims', size(p), ...
    'fov_offset_ac', offset, 'full_ac_dims', full); %#ok<NASGU>
save(f, 'p_complex', 'p_complex_info');
end
