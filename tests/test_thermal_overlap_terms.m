classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_thermal_overlap_terms < matlab.unittest.TestCase
% TEST_THERMAL_OVERLAP_TERMS  Interference of partly overlapping pulses
% (thermal_overlap_terms): which segments carry the interference term, and its
% phase for a shared clock and for per-pulse bursts. Pure logic.
%
%   results = runtests('tests/test_thermal_overlap_terms.m');

    properties
        p   % two transducers, 20 ms pulses every 200 ms for 0.4 s; T2 later by d
    end

    methods (TestMethodSetup)
        function setup(tc)
            p = struct();
            p.timing = struct('pd', 0.02, 'pri', 0.2, 'ptd', 0.4, 'ptri', 0.4, 'ptrd', 0.4, ...
                'pt_timestep', 0.01, 'post_pt_timestep', 0.1, 'post_ptri_dur', 0, ...
                'equal_step_duration', 0, 'async_schedule', 'custom');
            p.thermal = struct();
            p.modules.run_heating_sims = 1;
            d = 0.01 + 1 / (4 * 5e5);          % 10 ms plus a quarter period at 500 kHz
            p.transducer = struct('freq_hz', {5e5, 5e5}, 'timing_offset_s', {0, d}, ...
                                  'timing', {struct(), struct()});
            tc.p = p;
        end
    end

    methods (Test)

        function test_overlap_segments_and_clock_phase(tc)
            s = schedule(tc.p);
            ov = thermal_overlap_terms(s, [5e5 5e5], [1 2], 'clock');
            tc.verifyEqual(ov.pairs, [1 2]);
            % both on for 10 ms minus a quarter period in each of the two PRIs
            tc.verifyEqual(sum(s.dur(ov.active)), 2 * (0.02 - 0.01 - 0.5e-6), 'AbsTol', 1e-9);
            tc.verifyEqual(ov.cos_w(ov.active), ones(nnz(ov.active), 1));
            tc.verifyEqual(ov.thetas, {0});
            tc.verifyEqual(ov.cos_w(~ov.active), zeros(nnz(~ov.active), 1));
        end

        function test_burst_phase_from_onsets(tc)
            % theta = -2*pi*f*d: 10 ms is a whole number of periods, the quarter period is -pi/2
            s = schedule(tc.p);
            ov = thermal_overlap_terms(s, [5e5 5e5], [1 2], 'burst');
            tc.verifyEqual(ov.thetas{1}, -pi / 2, 'AbsTol', 1e-6);
            tc.verifyEqual(ov.sin_w(ov.active), -ones(nnz(ov.active), 1), 'AbsTol', 1e-6);
            tc.verifyEqual(ov.cos_w(ov.active), zeros(nnz(ov.active), 1), 'AbsTol', 1e-6);
        end

        function test_no_pair_across_frequencies_or_within_a_group(tc)
            % negative controls: different frequencies average out; one group is summed when combined
            s = schedule(tc.p);
            tc.verifyEmpty(thermal_overlap_terms(s, [5e5 3e5], [1 2], 'clock').pairs);
            tc.verifyEmpty(thermal_overlap_terms(s, [5e5 5e5], [1 1], 'clock').pairs);
        end

        function test_no_pair_without_overlap(tc)
            p = tc.p;
            p.transducer(2).timing_offset_s = 0.05;   % after T1's pulse ends
            s = schedule(p);
            tc.verifyEmpty(thermal_overlap_terms(s, [5e5 5e5], [1 2], 'clock').pairs);
        end

        function test_pulse_average_weights_rectangular(tc)
            % 20 ms pulses, T2 later by d (10 ms + a quarter period): the combined
            % pulse lasts 20 ms + d; each pulse is on 20 ms of it, both 20 ms - d
            s = schedule(tc.p);
            d = 0.01 + 1 / (4 * 5e5);
            ov = thermal_overlap_terms(s, [5e5 5e5], [1 2], 'clock');
            w = ov.pulse(1);
            T = 0.02 + d;
            tc.verifyEqual(w.t_union, T, 'AbsTol', 1e-12);
            tc.verifyEqual([w.wa w.wb w.wab], [0.02 0.02 0.02 - d] / T, 'AbsTol', 1e-12);
            tc.verifyEqual(w.cross_eta, 1);
        end

        function test_pulse_average_matches_time_integration(tc)
            % Ipa from the weights equals the time average of the instantaneous
            % intensity |a_a P_a + a_b P_b e^(i theta)|^2 over the combined pulse,
            % with and without a ramp, for several phases (linear superposition)
            s = schedule(tc.p);
            d = 0.01 + 1 / (4 * 5e5);
            Pa = 1.3 * exp(0.4i);  Pb = 0.8 * exp(-1.1i);
            for ramp = [0, 0.004]
                for shape = {'linear', 'tukey'}
                    ov = thermal_overlap_terms(s, [5e5 5e5], [1 2], 'clock', RampDur=ramp, RampShape=shape{1});
                    w = ov.pulse(1);
                    t  = linspace(0, 0.02 + d, 400001);
                    ea = env(t, 0.02, ramp, shape{1});
                    eb = env(t - d, 0.02, ramp, shape{1});
                    for th = [0, pi / 3, -pi / 2, pi]
                        direct  = trapz(t, abs(ea * Pa + eb * Pb * exp(1i * th)) .^ 2) / (0.02 + d);
                        weights = w.wa * abs(Pa)^2 + w.wb * abs(Pb)^2 + ...
                                  w.wab * real(2 * Pa * conj(Pb) * exp(-1i * th));
                        tc.verifyEqual(weights, direct, 'RelTol', 1e-4, ...
                            sprintf('ramp %g, %s, theta %g', ramp, shape{1}, th));
                    end
                end
            end
        end

        function test_pulse_average_lies_between_async_and_coherent(tc)
            % the reason for the weights: at a point where both fields are equal,
            % the combined-pulse average lies between one pulse alone and the
            % coherent sum while both are on (negative control: not the coherent peak)
            s = schedule(tc.p);
            w = thermal_overlap_terms(s, [5e5 5e5], [1 2], 'clock').pulse(1);
            P = 1;
            ipa = w.wa * P^2 + w.wb * P^2 + w.wab * 2 * P^2;
            tc.verifyGreaterThan(ipa, P^2);
            tc.verifyLessThan(ipa, (2 * P)^2);
        end

        function test_ramp_scales_interference_heat(tc)
            % ramped pulses: the interference term carries the mean envelope
            % product while both are on (< 1), rectangular pulses keep 1
            s = schedule(tc.p);
            ov = thermal_overlap_terms(s, [5e5 5e5], [1 2], 'clock', RampDur=0.004, RampShape='linear');
            tc.verifyLessThan(ov.pulse(1).cross_eta, 1);
            tc.verifyGreaterThan(ov.pulse(1).cross_eta, 0);
            tc.verifyEqual(ov.cos_w(ov.active), ov.pulse(1).cross_eta * ones(nnz(ov.active), 1), 'AbsTol', 1e-12);
        end

        function test_ipa_scale_divides_the_weights(tc)
            % ACOUSTIC_ANALYSIS multiplies Ipa by the ramp factor of timing.pd; the
            % weights are divided by it so that the product is the pulse average
            s = schedule(tc.p);
            w1 = thermal_overlap_terms(s, [5e5 5e5], [1 2], 'clock').pulse(1);
            w2 = thermal_overlap_terms(s, [5e5 5e5], [1 2], 'clock', IpaScale=0.8).pulse(1);
            tc.verifyEqual([w2.wa w2.wb w2.wab] * 0.8, [w1.wa w1.wb w1.wab], 'AbsTol', 1e-12);
        end

        function test_train_averaged_is_refused(tc)
            s = schedule(tc.p);
            s.pulse_model = 'train_averaged';
            tc.verifyError(@() thermal_overlap_terms(s, [5e5 5e5], [1 2], 'clock'), ...
                'thermal_overlap_terms:trainAveraged');
        end

    end
end

function s = schedule(p)
% thermal_schedule refuses overlap at one frequency; build the windows with the
% frequencies told apart, the pulse windows do not depend on them
w = warning('off', 'thermal_schedule:overlap');
c = onCleanup(@() warning(w));
s = thermal_schedule(p, 2, SourceTx=[1 2], SourceFreq=[5e5 5e5 + 1]);
end

function e = env(t, pd, ramp, shape)
% Independent envelope for the test (amplitude, pulse starting at t = 0)
e = double(t >= 0 & t <= pd);
if ramp > 0
    u = max(0, min(1, min(t, pd - t) / ramp));
    if strcmp(shape, 'tukey')
        u = (1 - cos(pi * u)) / 2;
    end
    e = e .* u;
end
end
