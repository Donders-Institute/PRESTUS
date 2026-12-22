classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_live_view < matlab.unittest.TestCase
% TEST_LIVE_VIEW  Live view figure frames ('watch' / 'stop') with and without an open figure.
%
% The 'watch' timer first fires before k-Wave opens its figure, and 'stop' runs after k-Wave
% closed it: with no figure open, neither may throw (a throwing timer callback stops the timer,
% so no frame is ever saved). With a figure open, 'stop' saves its last frame as a PNG; a
% waitbar alone is not a frame (negative control). With a layout ('data mode'), the plotted
% array is read from the figure's image in each k-Wave layout and saved as a data frame; after
% k-Wave closed its figure, 'stop' writes the last plane read. The 'transducer' action gives
% the bowl geometry the Nexus draws. No k-Wave run.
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

    methods (Test)
        function data_mode_reads_the_plotted_array(tc, layout)
            % k-Wave plots imagesc(y, x, p): the frame is read from CData in each
            % layout, scaled, as a data frame; no PNG
            c = reshape(1:12, 4, 3);                      % rows: k-Wave x
            f = figure('Visible', 'off');
            switch layout
                case 'axisymmetric'
                    imagesc(c); expected = [flipud(c(:, 2:end).'); c.'];
                case '2d'
                    imagesc(c); expected = c;
                case '3d'                                 % planeplot: x-z plane is subplot 2
                    subplot(2, 2, 1); imagesc(-c);
                    subplot(2, 2, 2); imagesc(c);
                    subplot(2, 2, 3); imagesc(-c);
                    expected = c;
            end
            meta = struct('quantity', 'pressure', 'units', 'MPa', 'scale', 1e-6, ...
                'spacing_mm', [0.5 1], 'layout', layout, 'clim', [-1 1], 'hide', 1);
            t = live_view('watch', tc.params, 'acoustic', meta);
            live_view('stop', tc.params, t);
            js = fullfile(tc.params.io.dir_output, 'live', 'acoustic_sub-001.json');
            tc.verifyTrue(isfile(js));
            tc.verifyFalse(isfile(tc.frame()), 'data mode writes no PNG');
            m = jsondecode(fileread(js));
            tc.verifyEqual(m.shape(:).', size(expected));
            tc.verifyFalse(isfield(m, 'layout') || isfield(m, 'scale') || isfield(m, 'hide'));
            fid = fopen(fullfile(fileparts(js), m.data), 'r', 'ieee-le');
            got = fread(fid, Inf, 'single'); fclose(fid);
            tc.verifyEqual(reshape(got, size(expected)), expected * 1e-6, 'RelTol', 1e-6);
            close(f);
        end

        function data_mode_stop_keeps_the_last_plane(tc)
            % k-Wave closes its figure before 'stop': the last plane read is written
            f = figure('Visible', 'off');
            imagesc(magic(4));
            meta = struct('quantity', 'pressure', 'units', 'MPa', 'scale', 1, ...
                'spacing_mm', [1 1], 'layout', '2d');
            t = live_view('watch', tc.params, 'acoustic', meta);
            feval(t.TimerFcn, t, []);                     % one tick while the figure is open
            close(f);
            live_view('stop', tc.params, t);
            js = fullfile(tc.params.io.dir_output, 'live', 'acoustic_sub-001.json');
            tc.verifyTrue(isfile(js));
            m = jsondecode(fileread(js));
            tc.verifyEqual(m.max, 16);
        end

        function transducer_geometry_for_the_bowl(tc)
            % The Nexus draws the bowl from aperture_mm, inner_mm, and roc_mm (0: flat)
            tr = struct('type', 'annular', 'annular', struct('elem_od_mm', [32 64], ...
                'elem_id_mm', [10 32], 'curv_radius_mm', 63.2));
            g = live_view('transducer', tc.params, tr);
            tc.verifyEqual([g.aperture_mm g.inner_mm g.roc_mm], [64 10 63.2]);
            tr.annular.curv_radius_mm = Inf;              % plane piston
            tc.verifyEqual(live_view('transducer', tc.params, tr).roc_mm, 0);
            mx = struct('type', 'matrix', 'matrix', struct('outer_diameter_mm', 50, 'is_curved', false));
            g = live_view('transducer', tc.params, mx);
            tc.verifyEqual([g.aperture_mm g.inner_mm g.roc_mm], [50 0 0]);
            % negative control: no aperture, no geometry (the Nexus keeps the marker)
            tc.verifyEmpty(fieldnames(live_view('transducer', tc.params, struct('type', 'annular', ...
                'annular', struct('curv_radius_mm', 60)))));
            tc.verifyEqual(jsonencode(live_view('transducer', tc.params, struct())), '{}');
        end
    end

    properties (TestParameter)
        layout = {'axisymmetric', '2d', '3d'}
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
