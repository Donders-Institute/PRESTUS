classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_freefield_prediction < matlab.unittest.TestCase
% TEST_FREEFIELD_PREDICTION  Analytical free-water ISPPA at the configured drive.
%
% FREEFIELD_PREDICTION reports the Rayleigh-integral peak for annular and
% matrix arrays. The annular case is checked against the exact on-axis
% O'Neil solution of a uniformly driven spherical bowl, per-element drive
% against a smaller bowl, and the drive dependence; the matrix case against
% MATRIX_FOCAL_PEAK with and without the steering correction. Negative
% controls: unsupported setups give NaN and 'none'.
%
%   results = runtests('tests/test_freefield_prediction.m');

    methods (Test)
        function annular_matches_oneil_bowl(tc)
            p = annular_params(1e4 * ones(1, 4));
            [I, method] = freefield_prediction(p);
            tc.verifyEqual(method, 'rayleigh_annular');
            tc.verifyEqual(I, oneil_peak_isppa(p, 32), 'RelTol', 0.01);
        end

        function annular_uses_per_element_drive(tc)
            % only the inner two rings driven: a bowl of 32 mm aperture
            p = annular_params([1e4 1e4 0 0]);
            I = freefield_prediction(p);
            tc.verifyEqual(I, oneil_peak_isppa(p, 16), 'RelTol', 0.01);
            tc.verifyLessThan(I, freefield_prediction(annular_params(1e4 * ones(1, 4))));
        end

        function intensity_is_quadratic_in_drive(tc)
            I1 = freefield_prediction(annular_params(1e4 * ones(1, 4)));
            I2 = freefield_prediction(annular_params(2e4 * ones(1, 4)));
            tc.verifyEqual(I2 / I1, 4, 'RelTol', 1e-10);
        end

        function matrix_matches_focal_peak(tc)
            [p, target_mm] = matrix_params();
            [I, method] = freefield_prediction(p);
            T = matrix_focal_peak(p, p.transducer, target_mm);
            tc.verifyEqual(method, 'rayleigh_matrix');
            tc.verifyEqual(I, T.peak_pressure_pa^2 / (2 * 1000 * 1500) * 1e-4, 'RelTol', 1e-10);
        end

        function matrix_applies_steering_correction_once(tc)
            [p, ~] = matrix_params();
            I0 = freefield_prediction(p);
            p.transducer.matrix.steering_correction = struct('model', 'scale', 'scale', 0.8);
            tc.verifyEqual(freefield_prediction(p) / I0, 0.64, 'RelTol', 1e-6);
            % CREATE_MATRIX_KARRAY already scaled elem_p_amp: not again
            p.transducer.matrix.steering_k = 0.8;
            tc.verifyEqual(freefield_prediction(p) / I0, 1, 'RelTol', 1e-6);
        end

        function unsupported_setups_give_none(tc)
            base = annular_params(1e4 * ones(1, 4));
            two = base; two.transducer = [base.transducer, base.transducer];
            nodrive = base; nodrive.transducer.annular = rmfield(nodrive.transducer.annular, 'elem_p_amp');
            badsize = base; badsize.transducer.annular.elem_p_amp = [1 2 3];
            [pm, ~] = matrix_params();
            clover = pm; clover.transducer.matrix.is_clover_setup = true;
            override = pm; override.transducer.matrix.elem_phase_override_deg = zeros(1, 16);
            other = base; other.transducer.type = 'custom';
            for c = {two, nodrive, badsize, clover, override, other}
                [I, method] = freefield_prediction(c{1});
                tc.verifyTrue(isnan(I));
                tc.verifyEqual(method, 'none');
            end
        end
    end
end

function p = annular_params(elem_p_amp)
% Four contiguous rings of a 64 mm bowl (R = 64 mm), 500 kHz, in phase
    p = struct();
    p.medium_properties.water = struct('sound_speed', 1500, 'density', 1000);
    p.transducer = struct('type', 'annular', 'freq_hz', 5e5);
    p.transducer.annular = struct('elem_n', 4, 'curv_radius_mm', 64, ...
        'elem_id_mm', [0 16 32 48], 'elem_od_mm', [16 32 48 64], ...
        'elem_phase_rad', zeros(1, 4), 'elem_p_amp', elem_p_amp);
end

function I = oneil_peak_isppa(p, a_mm)
% Peak of the exact on-axis O'Neil field of a uniform bowl of aperture
% radius a_mm, driven at the first element's surface pressure [W/cm^2]
    R = p.transducer.annular.curv_radius_mm * 1e-3;
    a = a_mm * 1e-3;
    k = 2 * pi * p.transducer.freq_hz / p.medium_properties.water.sound_speed;
    h = R - sqrt(R^2 - a^2);
    z = (1:0.01:128)' * 1e-3;
    z = z(abs(z - R) > 1e-6);
    G = abs(2 ./ (1 - z / R) .* sin(k / 2 * (sqrt((z - h).^2 + a^2) - z)));
    p0 = p.transducer.annular.elem_p_amp(1);
    rc = p.medium_properties.water.density * p.medium_properties.water.sound_speed;
    I = (p0 * max(G))^2 / (2 * rc) * 1e-4;
end

function [p, target_mm] = matrix_params()
% A flat 4 x 4 array of 3 x 3 mm elements (as TEST_STEERING_CORRECTION),
% steered to 30 mm on axis on a 0.5 mm grid
    p = struct();
    p.medium_properties.water = struct('sound_speed', 1500, 'density', 1000);
    p.grid = struct('resolution_mm', 0.5);
    tr = struct('type', 'matrix', 'freq_hz', 500e3);
    tr.matrix = struct('elem_shape', 'rect', 'elem_width_mm', 3, 'elem_height_mm', 3, ...
        'elem_p_amp', 1e5, 'outer_diameter_mm', 30, 'is_curved', false, 'curv_radius_mm', inf, ...
        'is_clover_setup', false);
    tr.matrix.matrix_shape = struct('type', 'define_here', 'define_here', struct('grid_shape', ...
        struct('type', 'rect', 'rect', struct('elem_n_row', 4, 'elem_n_col', 4, ...
        'elem_spacing_height_mm', 0.5, 'elem_spacing_width_mm', 0.5, 'sparsity_factor', 1))));
    tr.trans_pos = [50 50 10];
    tr.focus_pos = [50 50 70];
    p.transducer = tr;
    target_mm = [0 0 30];
end
