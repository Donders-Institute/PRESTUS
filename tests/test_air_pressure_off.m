classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_air_pressure_off < matlab.unittest.TestCase
% TEST_AIR_PRESSURE_OFF  Internal air as a pressure-release region (headmodel.air_cavities.model).
%
% TRANSDUCER_VELOCITY_SOURCE: normals towards the centre of curvature, amplitude
% p/(rho c), dense and CWSourceMatrix signals, nearest-bowl assignment for two
% transducers, the baseline-box offset. AIR_PRESSURE_OFF_SOURCE: no change with
% model 'none', the Dirichlet air mask, source/air overlap, refusals. Two small 2D
% k-Wave runs: the velocity source reproduces the additive pressure source in water,
% and the pressure in air stays zero with a shadow behind it (negative control: no air);
% the same through the elastic solver.
%
%   results = runtests('tests/test_air_pressure_off.m');

    methods (Test)

        function model_default_and_validation(tc)
            tc.verifyEqual(air_model(struct()), 'none');
            p = base_parameters();
            tc.verifyEqual(air_model(p), 'none');
            p.headmodel.air_cavities.model = "pressure_off";
            tc.verifyEqual(air_model(p), 'pressure_off');
            p.headmodel.air_cavities.model = 'pseudo_air';
            tc.verifyError(@() air_model(p), 'air_model:unknown');
        end

        function normals_and_amplitude(tc)
            [p, kgrid, source, medium] = arc_case();
            src = transducer_velocity_source(source, kgrid, medium, p);
            tc.verifyFalse(isfield(src, 'p') || isfield(src, 'p_mask'));
            tc.verifyEqual(src.u_mask, source.p_mask);
            idx = find(source.p_mask);
            [i, j] = ind2sub(size(source.p_mask), idx);
            c = p.transducer.trans_pos + [1 0] * p.transducer.annular.curv_radius_mm / p.grid.resolution_mm;
            n = (c - [i j]) ./ vecnorm(c - [i j], 2, 2);
            Z = medium.density * medium.sound_speed;
            tc.verifyEqual(src.ux(:, 7), source.p(:, 7) .* n(:, 1) / Z, 'RelTol', 1e-6);
            tc.verifyEqual(src.uy(:, 7), source.p(:, 7) .* n(:, 2) / Z, 'RelTol', 1e-6);
            % every point drives along the inward normal (towards the focus side)
            tc.verifyGreaterThan(min(n(:, 1)), 0);
        end

        function cw_source_matrix_rows(tc)
            [p, kgrid, source, medium] = arc_case();
            n_src = nnz(source.p_mask);
            re = linspace(1, 2, n_src)'; im = linspace(0, 1, n_src)';
            source.p = CWSourceMatrix(re, im, 2 * pi * 5e5, kgrid.dt, kgrid.Nt);
            dense = source; dense.p = full(source.p);
            a = transducer_velocity_source(source, kgrid, medium, p);
            b = transducer_velocity_source(dense, kgrid, medium, p);
            tc.verifyClass(a.ux, 'CWSourceMatrix');
            tc.verifyEqual(double(full(a.ux)), double(b.ux), 'AbsTol', 1e-6 * max(abs(double(b.ux(:)))));
        end

        function two_transducers_and_offset(tc)
            [p, kgrid, source, medium] = arc_case();
            % second, mirrored bowl on the other side of the grid
            p.transducer(2) = p.transducer(1);
            p.transducer(2).trans_pos = [kgrid.Nx - 5, 41];
            p.transducer(2).focus_pos = [kgrid.Nx - 5 - 40, 41];
            arc2 = makeArc([kgrid.Nx kgrid.Ny], p.transducer(2).trans_pos, round(63.2 / 1), 41, p.transducer(2).focus_pos);
            mask = source.p_mask | arc2;
            source.p = ones(nnz(mask), kgrid.Nt);
            source.p_mask = mask;
            src = transducer_velocity_source(source, kgrid, medium, p);
            [i, ~] = ind2sub(size(mask), find(mask));
            left = i < kgrid.Nx / 2;
            tc.verifyTrue(all(src.ux(left, 1) > 0), 'left bowl drives towards +x');
            tc.verifyTrue(all(src.ux(~left, 1) < 0), 'right bowl drives towards -x');
            % a box offset shifts the positions: same normals as the uncropped grid
            box = [3 2];
            sb = source; sb.p_mask = mask(box(1)+1:end, box(2)+1:end);
            sb.p = ones(nnz(sb.p_mask), kgrid.Nt);
            kb = kWaveGrid(size(sb.p_mask, 1), 1e-3, size(sb.p_mask, 2), 1e-3);
            kb.setTime(kgrid.Nt, kgrid.dt);
            o = transducer_velocity_source(sb, kb, medium, p, box);
            tc.verifyEqual(o.ux(:, 1), src.ux(:, 1), 'AbsTol', 1e-12);
        end

        function none_leaves_source_unchanged(tc)
            [p, kgrid, source, medium] = arc_case();
            out = air_pressure_off_source(p, source, kgrid, medium, true(size(source.p_mask)));
            tc.verifyEqual(out, source);
        end

        function dirichlet_air_and_overlap(tc)
            [p, kgrid, source, medium] = arc_case();
            p.headmodel.air_cavities.model = 'pressure_off';
            air = false(size(source.p_mask));
            air(60:66, 38:44) = true;
            air(find(source.p_mask, 1)) = true;            % one air voxel on the source
            tc.verifyWarning(@() air_pressure_off_source(p, source, kgrid, medium, air), ...
                'air_pressure_off_source:overlap');
            [out, info] = evalc_quiet(@() air_pressure_off_source(p, source, kgrid, medium, air));
            tc.verifyEqual(out.p_mode, 'dirichlet');
            tc.verifyEqual(size(out.p), [1, kgrid.Nt]);
            tc.verifyTrue(all(out.p == 0));
            tc.verifyFalse(any(out.p_mask(:) & out.u_mask(:)));
            tc.verifyEqual(info.n_air, 49);
            tc.verifyEqual(info.n_overlap, 1);
            % free water: velocity source only
            w = air_pressure_off_source(p, source, kgrid, medium, []);
            tc.verifyTrue(isfield(w, 'u_mask') && ~isfield(w, 'p_mask'));
        end

        function refusals(tc)
            [p, kgrid, source, medium] = arc_case();
            p.headmodel.air_cavities.model = 'pressure_off';
            q = p; q.grid.axisymmetric = 1;
            tc.verifyError(@() air_pressure_off_source(q, source, kgrid, medium, []), ...
                'air_pressure_off_source:axisymmetric');
            q = p; q.transducer.type = 'matrix';
            tc.verifyError(@() air_pressure_off_source(q, source, kgrid, medium, []), ...
                'air_pressure_off_source:transducerType');
        end

        function velocity_source_matches_pressure_source_in_water(tc)
            % 2D k-Wave: the velocity source radiates the same focal field as the
            % additive pressure source it replaces (within 10 %, same shape)
            [p, kgrid, source, medium] = arc_case();
            p.headmodel.air_cavities.model = 'pressure_off';
            pm_p = run2d(kgrid, medium, source);
            pm_u = run2d(kgrid, medium, evalc_quiet(@() air_pressure_off_source(p, source, kgrid, medium, [])));
            ax = 20:size(pm_p, 1) - 10;
            tc.verifyEqual(max(pm_u(ax, 41)) / max(pm_p(ax, 41)), 1, 'RelTol', 0.10);
            [~, kp] = max(pm_p(ax, 41)); [~, ku] = max(pm_u(ax, 41));
            tc.verifyLessThanOrEqual(abs(kp - ku), 3, 'focal peak within 3 voxels');
        end

        function air_held_at_zero_with_shadow(tc)
            [p, kgrid, source, medium] = arc_case();
            p.headmodel.air_cavities.model = 'pressure_off';
            air = false(size(source.p_mask));
            air(28:34, 36:46) = true;                       % on the axis, before the focus
            pm_air = run2d(kgrid, medium, evalc_quiet(@() air_pressure_off_source(p, source, kgrid, medium, air)));
            pm_ref = run2d(kgrid, medium, evalc_quiet(@() air_pressure_off_source(p, source, kgrid, medium, [])));
            tc.verifyLessThan(max(pm_air(air)), 1e-6 * max(pm_ref(:)), 'pressure in air held at zero');
            behind = 38:46;
            tc.verifyLessThan(max(pm_air(behind, 41)), 0.8 * max(pm_ref(behind, 41)), 'shadow behind the air');
            tc.verifyGreaterThan(max(pm_ref(air)), 0.1 * max(pm_ref(:)), 'negative control: field there without air');
        end

        function elastic_velocity_source_radiates_and_air_is_zero(tc)
            % The elastic backend passes the velocity source on (every component) and
            % holds all stress in air at zero (regression: only u_mode was copied once)
            [p, kgrid, source, medium] = arc_case();
            q = load_parameters();
            q.grid = p.grid;  q.grid.dims = [kgrid.Nx kgrid.Ny];
            q.transducer = p.transducer;  q.transducer.freq_hz = 3e5;
            q.headmodel.air_cavities.model = 'pressure_off';
            q.simulation.code_type = 'matlab_cpu';  q.simulation.precision = 'single';
            q.acoustic_backend = 'kwave_elastic';
            medium.alpha_coeff = 0;  medium.alpha_power = 2;
            air = false(size(source.p_mask));  air(28:34, 36:46) = true;
            sensor.mask = true(kgrid.Nx, kgrid.Ny);  sensor.record = {'p_max'};
            args = struct('PMLInside', false, 'PMLSize', 10, 'PlotSim', false);
            run = @(src) evalc_quiet(@() acoustic_simulation_elastic(kgrid, medium, src, sensor, args, q));
            ref = run(source);                                              % stress source, no air
            vel = run(evalc_quiet(@() air_pressure_off_source(q, source, kgrid, medium, [])));
            wair = run(evalc_quiet(@() air_pressure_off_source(q, source, kgrid, medium, air)));
            pr = reshape(double(ref.p_max), kgrid.Nx, kgrid.Ny);
            pv = reshape(double(vel.p_max), kgrid.Nx, kgrid.Ny);
            pa = reshape(double(wair.p_max), kgrid.Nx, kgrid.Ny);
            tc.verifyEqual(max(pv(:)) / max(pr(:)), 1, 'RelTol', 0.10, 'velocity source radiates like the stress source');
            tc.verifyLessThan(max(abs(pa(air))), 1e-3 * max(pv(:)), 'pressure in air held at zero');
        end
    end
end

function p = base_parameters()
    p = struct();
    p.headmodel.air_cavities = struct('source', 'simnibs');
    p.grid = struct('resolution_mm', 1, 'axisymmetric', 0);
    p.transducer = struct('type', 'annular', 'annular', struct('curv_radius_mm', 63.2, ...
        'dist_geom_ep_mm', 52.64, 'elem_od_mm', [20 41]), 'trans_pos', [5 41], 'focus_pos', [45 41]);
end

function [p, kgrid, source, medium] = arc_case()
% 2D, 1 mm grid, 300 kHz (5 points per wavelength): a 41 mm arc at x = 5 facing +x
    p = base_parameters();
    kgrid = kWaveGrid(80, 1e-3, 81, 1e-3);
    medium = struct('sound_speed', 1500, 'density', 1000);
    kgrid.makeTime(1500, 0.3, 80e-6);
    source.p_mask = makeArc([80 81], p.transducer.trans_pos, 63, 41, p.transducer.focus_pos);
    sig = toneBurst(1 / kgrid.dt, 3e5, 6);
    source.p = repmat([sig, zeros(1, kgrid.Nt - numel(sig))], nnz(source.p_mask), 1);
end

function pm = run2d(kgrid, medium, source) %#ok<INUSD> used inside evalc
    sensor.mask = true(kgrid.Nx, kgrid.Ny);
    sensor.record = {'p_max'}; %#ok<STRNU> used inside evalc
    [~, sd] = evalc(['kspaceFirstOrder2D(kgrid, medium, source, sensor, ''PMLInside'', false, ' ...
        '''PMLSize'', 10, ''PlotSim'', false)']);
    pm = reshape(sd.p_max, kgrid.Nx, kgrid.Ny);
end

function varargout = evalc_quiet(fn) %#ok<INUSD> used inside evalc
% Call fn with its console output suppressed
    varargout = cell(1, max(nargout, 1));
    [~, varargout{:}] = evalc('fn()');
end
