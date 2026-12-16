function varargout = live_view(action, parameters, varargin)
% LIVE_VIEW  Save the evolving fields of a simulation as frames for the Nexus
%
% With simulation.live_view = 1, frames of the evolving fields are saved at
% most every 5 s, also without the MATLAB desktop (batch runs, the Nexus,
% cluster jobs), each replacing the last:
%   - data frames ('data'): a 2D plane of the field as
%       <io.dir_output>/live/<stage>_sub-<id><affix>.f32  (float32, little-endian)
%     and its description, written last,
%       <io.dir_output>/live/<stage>_sub-<id><affix>.json
%     (quantity, units, spacing_mm, shape, order, min, max, markers as 0-based
%     plane indices). The Nexus draws them in its own theme. The thermal
%     simulation, jwave and BabelBrain write these.
%     The k-Wave MATLAB solvers plot the pressure field while they run
%     (PlotSim); 'watch' with a layout reads the plotted array from that
%     figure and saves it as a data frame, so the Nexus draws it in mm.
%   - figure frames ('frame', 'watch' without a layout): a figure saved as
%       <io.dir_output>/live/<stage>_sub-<id><affix>.png
% Each frame file is announced once with
%   [live] <stage> <path>
% from which the Nexus learns where to look.
%
% Use as:
%   on = live_view('enabled', parameters)
%   live_view('frame', parameters, fig, stage)          % save fig now (rate-limited)
%   live_view('frame', parameters, fig, stage, true)    % save fig now (always)
%   t = live_view('watch', parameters, stage)           % timer saving the newest figure (PNG)
%   t = live_view('watch', parameters, stage, meta)     % timer saving k-Wave's plotted field
%                                                       % as a data frame (meta.layout)
%   live_view('stop', parameters, t)                    % stop it and save a last frame
%   live_view('data', parameters, stage, plane, meta)    % save a data frame (rate-limited)
%   live_view('data', parameters, stage, plane, meta, true)   % ... always
%   file = live_view('file', parameters, stage)         % data frame (.json) path ('' when off),
%                                                       % for solvers that save frames themselves
%
% Input:
%   action     - 'enabled' | 'frame' | 'watch' | 'stop' | 'data' | 'file'
%   parameters - PRESTUS config (simulation.live_view, io.dir_output, subject_id,
%                io.output_affix)
%   plane      - 2D field, or a function handle returning it (evaluated only
%                when a frame is due, e.g. a gather from the GPU)
%   meta       - struct: quantity ('pressure' | 'temperature'), units, label,
%                spacing_mm ([2] mm), markers (struct of [2] 0-based indices),
%                optional clim ([2] fixed colour limits). For 'watch' also
%                layout ('axisymmetric' | '2d' | '3d', the k-Wave solver
%                plotting), scale (factor from the plotted values to units) and
%                hide (1: keep k-Wave's figure and progress bar off screen)
%
% Output:
%   'enabled': logical; 'watch': timer object ([] when live view is off);
%   'file': char path of the stage's frame ('' when live view is off)
%
% Note:
%   'watch' follows k-Wave's own figure: MATLAB runs the timer when k-Wave
%   calls drawnow while plotting, so frames follow the solver's plot updates.
%   With a layout it reads the image data (CData), not the rendering, so a
%   tick in the middle of k-Wave's redraw (axes not yet set to 'axis image')
%   cannot distort the frame; 'stop' writes the last plane read, as k-Wave
%   has closed its figure by then.
%   Plotting slows the solver down; live view is meant for checking a setup,
%   not for production runs. BabelBrain saves its frames itself (bb_progress.py,
%   environment variable PRESTUS_LIVE_FILE from 'file').
%
% See also: PRESTUS_PROGRESS, ACOUSTIC_SIMULATION, THERMAL_SIMULATION

    persistent LAST_WRITE ANNOUNCED
    if isempty(LAST_WRITE); LAST_WRITE = containers.Map(); end
    if isempty(ANNOUNCED); ANNOUNCED = containers.Map(); end
    min_interval_s = 5;

    switch action
        case 'enabled'
            varargout{1} = is_on(parameters);

        case 'file'
            varargout{1} = '';
            if is_on(parameters)
                varargout{1} = data_file(parameters, varargin{1});
            end

        case 'data'
            [stage, plane, meta] = varargin{1:3};
            force = numel(varargin) >= 4 && varargin{4};
            if ~is_on(parameters)
                return
            end
            file = data_file(parameters, stage);
            if ~force && LAST_WRITE.isKey(file) && toc(LAST_WRITE(file)) < min_interval_s
                return
            end
            LAST_WRITE(file) = tic;
            if write_data(plane, meta, file) && ~ANNOUNCED.isKey(file)
                ANNOUNCED(file) = true;
                fprintf('[live] %s %s\n', stage, file);
            end

        case 'frame'
            [fig, stage] = varargin{1:2};
            force = numel(varargin) >= 3 && varargin{3};
            if ~is_on(parameters) || isempty(fig) || ~isgraphics(fig, 'figure')
                return
            end
            file = frame_file(parameters, stage);
            if ~force && LAST_WRITE.isKey(file) && toc(LAST_WRITE(file)) < min_interval_s
                return
            end
            LAST_WRITE(file) = tic;
            if write_frame(fig, file) && ~ANNOUNCED.isKey(file)
                ANNOUNCED(file) = true;
                fprintf('[live] %s %s\n', stage, file);
            end

        case 'watch'
            stage = varargin{1};
            meta = struct();
            if numel(varargin) >= 2 && isstruct(varargin{2}); meta = varargin{2}; end
            varargout{1} = [];
            if ~is_on(parameters)
                return
            end
            % UserData: stage, meta and the last plane read (data mode)
            state = struct('stage', stage, 'meta', meta, 'plane', []);
            hide = isfield(meta, 'hide') && logical(meta.hide);
            % hidden figure: the first tick comes soon, to take the progress
            % bar (which k-Wave shows explicitly) off screen
            t = timer('Period', min_interval_s, 'ExecutionMode', 'fixedSpacing', ...
                'BusyMode', 'drop', 'StartDelay', ifelse(hide, 0.5, min_interval_s), ...
                'UserData', state);
            t.TimerFcn = @(src, ~) watch_tick(parameters, src);
            start(t);
            varargout{1} = t;

        case 'stop'
            t = varargin{1};
            if isempty(t) || ~isvalid(t)
                return
            end
            state = t.UserData;
            stop(t); delete(t);
            if ~isstruct(state) || isempty(state.stage)
                return
            end
            if is_data_mode(state.meta)
                plane = read_plane(newest_figure(), state.meta);
                if isempty(plane); plane = state.plane; end
                if ~isempty(plane)
                    live_view('data', parameters, state.stage, plane, data_meta(state.meta), true);
                end
            else
                live_view('frame', parameters, newest_figure(), state.stage, true);
            end

        otherwise
            error('live_view:action', 'Unknown action ''%s''.', action);
    end
end

function on = is_on(parameters)
    on = isfield(parameters, 'simulation') && isfield(parameters.simulation, 'live_view') && ...
        ~isempty(parameters.simulation.live_view) && logical(parameters.simulation.live_view(1));
end

function file = frame_file(parameters, stage)
    file = fullfile(char(parameters.io.dir_output), 'live', ...
        sprintf('%s_sub-%03d%s.png', stage, parameters.subject_id, char(parameters.io.output_affix)));
end

function file = data_file(parameters, stage)
    file = frame_file(parameters, stage);
    file = [file(1:end-4) '.json'];
end

function ok = write_data(plane, meta, file)
% The plane as float32 (column-major) and its description, each via a
% temporary file and a rename; the description last, so a reader that sees it
% finds the matching data.
    ok = false;
    try
        if isa(plane, 'function_handle')
            plane = plane();
        end
        plane = single(gather(squeeze(plane)));
        folder = fileparts(file);
        if ~isfolder(folder); mkdir(folder); end
        raw = [file(1:end-5) '.f32'];
        fid = fopen([raw '.part'], 'w', 'ieee-le');
        fwrite(fid, plane, 'single');
        fclose(fid);
        movefile([raw '.part'], raw, 'f');
        [~, raw_name, raw_ext] = fileparts(raw);
        meta.data = [raw_name raw_ext];
        meta.shape = size(plane);
        meta.order = 'F';
        meta.min = double(min(plane(:)));
        meta.max = double(max(plane(:)));
        fid = fopen([file '.part'], 'w', 'n', 'UTF-8');
        fprintf(fid, '%s', jsonencode(meta));      % in the file's encoding ('°C')
        fclose(fid);
        movefile([file '.part'], file, 'f');
        ok = true;
    catch me
        warning('live_view:data', 'Live view frame not written (%s).', me.message);
    end
end

function watch_tick(parameters, t)
% Timer callback of 'watch'. MATLAB stops a timer whose callback throws, so a
% failed tick is reported and the next one tries again.
    try
        state = t.UserData;
        if isfield(state.meta, 'hide') && logical(state.meta.hide)
            hide_figures();
        end
        if ~is_data_mode(state.meta)
            live_view('frame', parameters, newest_figure(), state.stage);
            return
        end
        plane = read_plane(newest_figure(), state.meta);
        if isempty(plane)
            return                                  % before k-Wave opened its figure
        end
        state.plane = plane;                        % for 'stop', after k-Wave closed it
        t.UserData = state;
        live_view('data', parameters, state.stage, plane, data_meta(state.meta));
    catch me
        warning('live_view:tick', 'Live view frame not written (%s).', me.message);
    end
end

function tf = is_data_mode(meta)
    tf = isstruct(meta) && isfield(meta, 'layout') && ~isempty(meta.layout);
end

function meta = data_meta(meta)
% The frame description without the fields only 'watch' reads.
    meta = rmfield(meta, intersect(fieldnames(meta), {'layout', 'scale', 'hide'}));
end

function hide_figures()
% Keep k-Wave's plot and its progress bar off screen (simulation.interactive = 0).
    figs = findall(groot, 'Type', 'figure', 'Visible', 'on');
    set(figs, 'Visible', 'off');
end

function plane = read_plane(fig, meta)
% kwave_plane in the frame's units (meta.scale, default 1).
    plane = kwave_plane(fig, meta.layout);
    if ~isempty(plane) && isfield(meta, 'scale') && ~isempty(meta.scale)
        plane = plane * meta.scale;
    end
end

function plane = kwave_plane(fig, layout)
% The pressure plane k-Wave last plotted, read from its image (CData), in the
% frame convention: 1st axis across, 2nd (beam axis) downwards. k-Wave plots
% imagesc(y, x, p), so CData rows are its x axis.
%   axisymmetric: CData is [axial x radial]; transposed and mirrored about the axis
%   2d:           CData is [x y] = [lateral x axial] in PRESTUS grids
%   3d:           the x-z plane (subplot 2 of k-Wave's planeplot), [x z]
% [] when there is no such image.
    plane = [];
    if isempty(fig) || ~isgraphics(fig, 'figure')
        return
    end
    ims = findobj(fig, 'Type', 'image');
    if isempty(ims)
        return
    end
    switch layout
        case 'axisymmetric'
            c = double(ims(1).CData).';
            plane = [flipud(c(2:end, :)); c];
        case '2d'
            plane = double(ims(1).CData);
        case '3d'
            for k = 1:numel(ims)
                pos = get(ancestor(ims(k), 'axes'), 'Position');
                if pos(1) > 0.5 && pos(2) > 0.5      % subplot(2, 2, 2): top right
                    plane = double(ims(k).CData);
                    return
                end
            end
        otherwise
            error('live_view:layout', 'Unknown layout ''%s''.', layout);
    end
end

function out = ifelse(cond, a, b)
    if cond; out = a; else; out = b; end
end

function fig = newest_figure()
% The most recently created figure that is not a waitbar (k-Wave opens one
% next to its plot); [] when there is none, e.g. before the solver opens its
% figure or after it closed it.
    fig = [];
    figs = findall(groot, 'Type', 'figure');
    if isempty(figs)
        return
    end
    tags = get(figs, 'Tag');            % char for one figure, cell for several
    figs = figs(~strcmp(cellstr(tags), 'TMWWaitbar'));
    if isempty(figs)
        return
    end
    nums = arrayfun(@figure_number, figs);   % NaN for figures without an integer handle
    if all(isnan(nums))
        fig = figs(1);           % findall lists the newest first
    else
        [~, i] = max(nums);
        fig = figs(i);
    end
end

function n = figure_number(f)
% The figure's number; NaN when it has none (IntegerHandle off: Number is
% empty, which arrayfun's uniform output cannot take).
    n = NaN;
    if isgraphics(f, 'figure') && ~isempty(f.Number)
        n = double(f.Number);
    end
end

function ok = write_frame(fig, file)
% Write via a temporary file and rename, so a reader never sees half a PNG.
    ok = false;
    try
        folder = fileparts(file);
        if ~isfolder(folder); mkdir(folder); end
        tmp = [file(1:end-4) '.part.png'];
        if exist('exportgraphics', 'file')
            exportgraphics(fig, tmp, 'Resolution', 96);
        else
            print(fig, tmp, '-dpng', '-r96');
        end
        movefile(tmp, file, 'f');
        ok = true;
    catch me
        warning('live_view:write', 'Live view frame not written (%s).', me.message);
    end
end
