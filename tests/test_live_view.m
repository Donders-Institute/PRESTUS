classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_live_view < matlab.unittest.TestCase
% TEST_LIVE_VIEW  Live view figure frames ('watch' / 'stop') with and without an open figure.
%
% The 'watch' timer first fires before k-Wave opens its figure, and 'stop' runs after k-Wave
% closed it: with no figure open, neither may throw (a throwing timer callback stops the timer,
% so no frame is ever saved). With a figure open, 'stop' saves its last frame as a PNG; a
% waitbar alone is not a frame (negative control). No k-Wave run.
%
% Run with:   results = runtests('tests/test_live_view.m');

    properties
        params
        open_before
    end

    methods (TestMethodSetup)
        function setup(tc)
            root = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            p = struct();
            p.simulation.live_view = 1;
            p.io.dir_output = root;
            p.io.output_affix = '';
            p.subject_id = 1;
            tc.params = p;
            tc.open_before = findall(groot, 'Type', 'figure');
            tc.addTeardown(@() close_new_figures(tc.open_before));
        end
    end

    methods (Test)
        function stop_without_figure_does_not_throw(tc)
            close_new_figures(tc.open_before);
            tc.assumeEmpty(findall(groot, 'Type', 'figure'), 'Other figures are open in this session.');
            t = live_view('watch', tc.params, 'acoustic');
            tc.verifyClass(t, 'timer');
            tc.verifyWarningFree(@() live_view('stop', tc.params, t));
            tc.verifyFalse(isfile(tc.frame()));
        end

        function timer_survives_ticks_without_figure(tc)
            close_new_figures(tc.open_before);
            tc.assumeEmpty(findall(groot, 'Type', 'figure'), 'Other figures are open in this session.');
            t = live_view('watch', tc.params, 'acoustic');
            cleanup = onCleanup(@() live_view('stop', tc.params, t)); %#ok<NASGU>
            pause(11);                                  % two ticks (5 s period) with no figure
            tc.verifyEqual(t.Running, 'on');
        end

        function stop_saves_the_open_figure(tc)
            f = figure('Visible', 'off');
            imagesc(magic(8));
            t = live_view('watch', tc.params, 'acoustic');
            live_view('stop', tc.params, t);
            tc.verifyTrue(isfile(tc.frame()));
            close(f);
        end

        function waitbar_alone_is_not_a_frame(tc)
            close_new_figures(tc.open_before);
            tc.assumeEmpty(findall(groot, 'Type', 'figure'), 'Other figures are open in this session.');
            w = waitbar(0.5);
            set(w, 'Visible', 'off');
            t = live_view('watch', tc.params, 'acoustic');
            live_view('stop', tc.params, t);
            tc.verifyFalse(isfile(tc.frame()));
            close(w);
        end
    end

    methods
        function file = frame(tc)
            file = fullfile(tc.params.io.dir_output, 'live', 'acoustic_sub-001.png');
        end
    end
end

function close_new_figures(before)
    figs = findall(groot, 'Type', 'figure');
    delete(setdiff(figs, before));
end
