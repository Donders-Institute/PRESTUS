function checks = check_run_settings(parameters, options)
% CHECK_RUN_SETTINGS  Stop before any computation on settings that would fail a later stage
%
% Some settings are only read by a late stage, so a run with an invalid value
% fails after the acoustic simulation has already used its compute time. This
% check repeats those stages' own tests on the parameters alone and stops with
% one error that lists every problem. It complements CHECK_TOOL_AVAILABILITY
% (tools) and checks settings only; it reads no data.
%
% Checks, by condition:
%   thermal timing     modules.run_heating_sims: the pulse protocol (timing.*)
%                      must divide into whole time steps (THERMAL_PARAMETERS).
%                      Skipped for async runs with timing.async_schedule
%                      'custom', where each transducer brings its own timing.
%   ISPPA baseline     transducer(1).target_isppa_wcm2 set, the acoustic
%                      simulation runs with k-Wave or jwave, and
%                      modules.run_water_baseline = 0 with no calibration ISPPA
%                      recorded for the transducer: no free-water baseline will
%                      exist, so ISPPA scaling would stop the run
%                      (ISPPA_SCALE_FACTOR). Not checked when starting from
%                      path.acoustic_input.
%   output folder      the output folder (or its nearest existing parent) must
%                      be writable; less than 1 GB free stops the run, less than
%                      10 GB free warns (prestus:lowDiskSpace).
%
% Use as:
%   check_run_settings(parameters)
%   checks = check_run_settings(parameters, Context="submit")
%
% Input:
%   parameters      - PRESTUS config (after load_parameters)
%   options.Context - "run" (default) or "submit"; used in messages only
%
% Output:
%   checks - struct array with fields name, ok, detail (one entry per check)
%
% See also: CHECK_TOOL_AVAILABILITY, THERMAL_PARAMETERS, NEEDS_WATER_BASELINE,
%           ISPPA_SCALE_FACTOR, PRESTUS_PIPELINE_START

    arguments
        parameters (1,1) struct
        options.Context (1,1) string {mustBeMember(options.Context, ["run", "submit"])} = "run"
    end

    checks = struct('name', {}, 'ok', {}, 'detail', {});

    % ---- thermal timing ----
    if module_on(parameters, 'run_heating_sims') && ~custom_async_timing(parameters)
        try
            thermal_parameters(parameters, true);
            checks(end+1) = make_check('thermal timing', true, '');
        catch err
            checks(end+1) = make_check('thermal timing', false, sprintf( ...
                '%s (timing.* is read by the thermal stage, after the acoustic simulation).', ...
                err.message));
        end
    end

    % ---- ISPPA baseline ----
    [needs_check, target, cal_isppa] = isppa_baseline_inputs(parameters);
    if needs_check
        mode = get_field(parameters, {'modules', 'run_water_baseline'}, 'auto');
        mode_off = ~(ischar(mode) || isstring(mode)) && isscalar(mode) && ...
            (islogical(mode) || isnumeric(mode)) && double(mode) == 0;
        ok = ~(mode_off && ~isfinite(cal_isppa));
        checks(end+1) = make_check('ISPPA baseline', ok, sprintf( ...
            ['transducer(1).target_isppa_wcm2 = %g W/cm², but modules.run_water_baseline = 0 and ' ...
             'the transducer has no calibration ISPPA, so no free-water baseline will exist and ' ...
             'ISPPA scaling stops the run after the acoustic simulation. Set ' ...
             'modules.run_water_baseline to ''auto'', or remove target_isppa_wcm2.'], target));
    end

    % ---- output folder ----
    out_dir = '';
    try
        out_dir = char(get_output_dir(parameters));
    catch
        % No output folder resolvable from these parameters: nothing to check.
    end
    if ~isempty(out_dir)
        [ok, detail, free_gb] = check_output_folder(out_dir);
        checks(end+1) = make_check('output folder', ok, detail);
        if ok && isfinite(free_gb) && free_gb < 10
            warning('prestus:lowDiskSpace', ...
                'Only %.1f GB free at %s; a 3D run can write several GB.', free_gb, out_dir);
        end
    end

    % ---- report ----
    failed = checks(~[checks.ok]);
    if ~isempty(failed)
        lines = arrayfun(@(c) sprintf('  - %s: %s', c.name, c.detail), failed, 'UniformOutput', false);
        error('prestus:invalidRunSettings', ...
            'Settings that would stop the run at a later stage (context: %s):\n%s', ...
            options.Context, strjoin(lines, newline));
    end
    if ~isempty(checks)
        fprintf('[settings check] %s: %s ok\n', options.Context, strjoin({checks.name}, ', '));
    end
end

% -------------------------------------------------------------------------
function [needs_check, target, cal_isppa] = isppa_baseline_inputs(parameters)
% Inputs of the ISPPA-baseline check, and whether it applies to this run.
    needs_check = false;
    target = NaN;
    cal_isppa = NaN;
    if ~isfield(parameters, 'transducer') || isempty(parameters.transducer)
        return
    end
    tr1 = parameters.transducer(1);
    if isfield(tr1, 'target_isppa_wcm2')
        t = tr1.target_isppa_wcm2;
        if isnumeric(t) && ~isempty(t) && isfinite(t(1))
            target = double(t(1));
        end
    end
    if isfield(tr1, 'tx_calibration') && isstruct(tr1.tx_calibration) && ...
            isfield(tr1.tx_calibration, 'isppa_wcm2')
        c = tr1.tx_calibration.isppa_wcm2;
        if isnumeric(c) && isscalar(c) && isfinite(c) && c > 0
            cal_isppa = double(c);
        end
    end
    backend = lower(char(string(get_field(parameters, {'acoustic_backend'}, 'kwave'))));
    from_input = ~isempty(char(string(get_field(parameters, {'path', 'acoustic_input'}, ''))));
    % Multi-ISPPA sweeps always run their own baseline; coherent multi-transducer
    % runs calibrate each drive separately.
    needs_check = isfinite(target) && module_on(parameters, 'run_acoustic_sims') && ...
        any(strcmp(backend, {'kwave', 'kwave_elastic', 'jwave'})) && ~from_input && ...
        ~is_multi_isppa_mode(parameters) && numel(parameters.transducer) == 1;
end

% -------------------------------------------------------------------------
function [ok, detail, free_gb] = check_output_folder(out_dir)
% Writable output folder (or nearest existing parent) and its free space.
    free_gb = NaN;
    probe = out_dir;
    while ~isfolder(probe)
        parent = fileparts(probe);
        if isempty(parent) || strcmp(parent, probe)
            ok = false;
            detail = sprintf('No existing parent folder for the output folder %s.', out_dir);
            return
        end
        probe = parent;
    end
    [st, attr] = fileattrib(probe);
    if ~st || ~attr.UserWrite
        ok = false;
        detail = sprintf('%s is not writable (output folder %s).', probe, out_dir);
        return
    end
    if usejava('jvm')
        free_gb = double(java.io.File(probe).getUsableSpace()) / 1024^3;
    end
    ok = ~(isfinite(free_gb) && free_gb < 1);
    detail = sprintf('Only %.2f GB free at %s.', free_gb, probe);
end

% -------------------------------------------------------------------------
function tf = custom_async_timing(parameters)
    tf = is_async_mode(parameters) && ...
        strcmpi(char(string(get_field(parameters, {'timing', 'async_schedule'}, 'pulses'))), 'custom');
end

function c = make_check(name, ok, detail)
    c = struct('name', name, 'ok', logical(ok), 'detail', detail);
end

function tf = module_on(parameters, name)
% Numeric/logical flags; text values (e.g. 'auto') count as on. A missing,
% empty or YAML-null (~) flag counts as off: these checks only fire for a
% stage that will run.
    v = get_field(parameters, {'modules', name}, 0);
    if ischar(v) || isstring(v)
        tf = ~any(strcmpi(strtrim(char(v)), {'0', 'off', 'false', 'no', 'never'}));
        return
    end
    try
        tf = ~isempty(v) && any(logical(v(:)));
    catch
        tf = false;   % yaml.Null and other non-numeric values
    end
end
