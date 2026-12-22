function report_path = generate_simulation_report(parameters)
% GENERATE_SIMULATION_REPORT  Generate a self-contained HTML simulation report
%
% Consolidates all PRESTUS simulation outputs (CSV data, images, logs)
% into a single portable HTML file with an ITRUSST non-significant risk assessment showing
% colour-coded metrics against ITRUSST consensus limits.
%
% Use as:
%   report_path = generate_simulation_report(parameters)
%
% Input:
%   parameters - (1,1) simulation parameters struct
%
% Output:
%   report_path - path to the generated HTML file
%
% See also: GENERATE_UNCERTAINTY_REPORT, CSS_STYLES_BASE

arguments
    parameters (1,1) struct
end

report_path = '';

try
    parameters = resolve_io_dirs(parameters);

    %% Determine output path
    subject_id = parameters.subject_id;
    medium = parameters.simulation.medium;
    is_layered = contains(medium, {'layered', 'phantom'});
    affix = '';
    if isfield(parameters.io, 'output_affix')
        affix = parameters.io.output_affix;
    end

    % Visual skin (report.style / report.style_switcher)
    style_opts = report_styles.options(parameters);

    report_filename = sprintf('sub-%03d_%s_report%s.html', subject_id, medium, affix);
    report_path = fullfile(parameters.io.dir_reports, report_filename);

    %% Load CSV data if available
    csv_table = [];
    if isfield(parameters.io, 'filename_table') && isfile(parameters.io.filename_table)
        try
            csv_table = read_metrics_table(parameters.io.filename_table);
        catch ME
            % The report is still written without this input; the reason is shown.
            warn('PRESTUS:report:inputUnreadable', 'Report: %s not read: %s', 'metrics table', ME.message);
            csv_table = [];
        end
    end

    %% Build HTML sections
    html_parts = {};

    html_parts{end+1} = '<!DOCTYPE html>';
    html_parts{end+1} = sprintf('<html lang="en" data-theme="light" data-style="%s">', style_opts.name);
    html_parts{end+1} = '<head>';
    html_parts{end+1} = '<meta charset="UTF-8">';
    html_parts{end+1} = '<meta name="viewport" content="width=device-width, initial-scale=1.0">';
    % Set theme before first paint to avoid a flash of the wrong theme
    html_parts{end+1} = ['<script>try{var t=localStorage.getItem("prestus-theme")||' ...
        '((window.matchMedia&&matchMedia("(prefers-color-scheme:dark)").matches)?"dark":"light");' ...
        'document.documentElement.setAttribute("data-theme",t);}catch(e){}</script>'];
    html_parts{end+1} = sprintf('<title>PRESTUS Report — sub-%03d %s%s</title>', subject_id, medium, affix);
    html_parts{end+1} = '<style>';
    html_parts{end+1} = css_styles();
    html_parts{end+1} = report_styles.css(style_opts);
    html_parts{end+1} = '</style>';
    html_parts{end+1} = '</head>';
    html_parts{end+1} = '<body>';
    html_parts{end+1} = '<a id="top"></a>';

    % Table of contents (sticky nav bar)
    try
        html_parts{end+1} = build_toc(parameters, is_layered, report_styles.switcher(style_opts));
    catch ME
        html_parts{end+1} = html_utils.section_error('Table of Contents', ME);
    end

    % Header with the report title (always open, no toggle): first, at the top
    try
        html_parts{end+1} = build_header(subject_id, medium, affix, parameters, is_layered);
    catch ME
        html_parts{end+1} = html_utils.section_error('Header', ME);
    end

    % Verdict banner: overall pass/fail against ITRUSST NSR limits
    try
        html_parts{end+1} = build_safety_banner(csv_table, parameters, is_layered);
    catch ME
        html_parts{end+1} = html_utils.section_error('Non-significant risk verdict', ME);
    end

    % ITRUSST Non-Significant Risk Assessment (ITRUSST-limited metrics only)
    try
        html_parts{end+1} = build_safety_dashboard(csv_table, parameters, is_layered);
    catch ME
        html_parts{end+1} = html_utils.section_error('ITRUSST Non-Significant Risk Assessment', ME);
    end

    % Other (informational) exposure metrics
    try
        html_parts{end+1} = build_other_metrics(csv_table, parameters, is_layered);
    catch ME
        html_parts{end+1} = html_utils.section_error('Other exposure metrics', ME);
    end

    % Methods Boilerplate (collapsed by default)
    try
        html_parts{end+1} = html_utils.collapsible('Methods', ...
            build_methods_boilerplate(parameters, is_layered, csv_table), false, 'methods');
    catch ME
        html_parts{end+1} = html_utils.section_error('Methods', ME);
    end

    % Simulation Summary (always open, no toggle)
    try
        html_parts{end+1} = build_simulation_summary(csv_table, parameters, is_layered);
    catch ME
        html_parts{end+1} = html_utils.section_error('Simulation Summary', ME);
    end

    % Configuration Summary (collapsed by default)
    try
        html_parts{end+1} = html_utils.collapsible('Configuration Summary', ...
            [build_config_summary(parameters, csv_table) ...
             '<h3>Full configuration (as used by prestus_pipeline)</h3>' ...
             build_config_dump(parameters)], false, 'config');
    catch ME
        html_parts{end+1} = html_utils.section_error('Configuration Summary', ME);
    end

    % Medium Properties (layered only, collapsed by default)
    if is_layered
        try
            html_parts{end+1} = html_utils.collapsible('Medium Properties', ...
                build_medium_properties_section(parameters), false, 'medium');
        catch ME
            html_parts{end+1} = html_utils.section_error('Medium Properties', ME);
        end
    end

    % pseudoCT [Optional] (collapsed by default)
    try
        if pct_skull_mapped(parameters)
            html_parts{end+1} = html_utils.collapsible('pseudo-CT', ...
                build_pseudoCT_section(parameters), ...
                false, 'pseudoCT');
        end
    catch ME
        html_parts{end+1} = html_utils.section_error('pseudo-CT', ME);
    end

    % Positioning (open by default)
    try
        html_parts{end+1} = html_utils.collapsible('Transducer Positioning', ...
            build_positioning_section(parameters, subject_id, affix), true, 'positioning');
    catch ME
        html_parts{end+1} = html_utils.section_error('Positioning', ME);
    end

    % Acoustic Results (open by default)
    try
        html_parts{end+1} = html_utils.collapsible('Acoustic Results', ...
            build_acoustic_section(csv_table, parameters, subject_id, medium, affix, is_layered), true, 'acoustic');
    catch ME
        html_parts{end+1} = html_utils.section_error('Acoustic Results', ME);
    end

    % Thermal Results (open by default, conditional)
    try
        if isfield(parameters.modules, 'run_heating_sims') && parameters.modules.run_heating_sims
            html_parts{end+1} = html_utils.collapsible('Thermal Results', ...
                build_thermal_section(csv_table, parameters, subject_id, medium, affix, is_layered), true, 'thermal');
        end
    catch ME
        html_parts{end+1} = html_utils.section_error('Thermal Results', ME);
    end

    % Diagnostics — links to the segmentation and debug reports
    try
        if has_diagnostics(parameters, is_layered)
            html_parts{end+1} = html_utils.collapsible('Diagnostics', ...
                build_debug_section(parameters, subject_id, medium, affix), false, 'debug');
        end
    catch ME
        html_parts{end+1} = html_utils.section_error('Diagnostics', ME);
    end

    % Post-hoc Water Simulation (collapsed by default, layered only)
    if is_layered
        try
            html_parts{end+1} = html_utils.collapsible('Post-hoc Water Simulation', ...
                build_posthoc_section(parameters), false, 'posthoc');
        catch ME
            html_parts{end+1} = html_utils.section_error('Post-hoc Water Simulation', ME);
        end
    end

    % Performance (collapsed by default)
    try
        html_parts{end+1} = html_utils.collapsible('Performance', ...
            build_performance_section(parameters, subject_id, medium, affix), false, 'performance');
    catch ME
        html_parts{end+1} = html_utils.section_error('Performance', ME);
    end

    % Log (collapsed by default)
    try
        html_parts{end+1} = html_utils.collapsible('Log', ...
            build_log_section(parameters, subject_id, medium, affix), false, 'log');
    catch ME
        html_parts{end+1} = html_utils.section_error('Log', ME);
    end

    % Footer
    html_parts{end+1} = '<footer>';
    html_parts{end+1} = sprintf('<p>Generated by PRESTUS %s</p>', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
    html_parts{end+1} = '</footer>';
    % Lightbox overlay (markup) + shared interactive scripts (theme, search,
    % scroll-spy, meter fill, lightbox zoom/compare)
    html_parts{end+1} = html_utils.lightbox();
    html_parts{end+1} = report_scripts.common();
    html_parts{end+1} = report_styles.script(style_opts);

    html_parts{end+1} = '</body>';
    html_parts{end+1} = '</html>';

    %% Write HTML file
    fid = fopen(report_path, 'w', 'n', 'UTF-8');
    if fid == -1
        warn('generate_simulation_report:fileOpen', 'Cannot open %s for writing.', report_path);
        return
    end
    fprintf(fid, '%s\n', html_parts{:});
    fclose(fid);

    fprintf('HTML report saved to: %s\n', report_path);

catch ME
    warn('generate_simulation_report:failed', ...
        'Report generation failed: %s\n%s', ME.message, getReport(ME, 'extended'));
    report_path = '';
end

end

%% ========================================================================
%  SAFETY DASHBOARD
%  ========================================================================

function html = build_safety_dashboard(csv_table, parameters, is_layered)
% ITRUSST Non-Significant Risk Assessment: the configured mechanical criterion
% (report.nsr_mechanical) and thermal criterion (report.nsr_thermal). The other
% ITRUSST thermal criteria are alternatives (Aubry et al., 2025, Table 1); tick
% boxes show them for inspection. The verdict (build_safety_banner) uses the
% configured criteria only. Informational metrics live in build_other_metrics.
    limits = get_risk_limits(is_layered, csv_table, report_temp_0(parameters));
    [use_iso, iso_map] = local_cem43_iso(parameters);
    crit = nsr_criteria(parameters, is_layered);

    html = '<section class="report-section" id="safety">';
    html = [html '<h2>ITRUSST Non-Significant Risk Assessment</h2>'];
    if ~is_layered
        html = [html '<div class="medium-banner medium-water">' ...
            '<strong>Water / Free-field</strong> &mdash; tissue-specific levels do not apply; ' ...
            'the mechanical criterion uses MI in free water (MI<sub>tc</sub> needs intracranial tissue).</div>'];
    end

    m = criterion_option(crit.mechanical);
    html = [html sprintf(['<div class="dash-group-label mech"><span class="dot"></span><span class="t">Mechanical</span>' ...
        '<span class="s">applied: %s (<code>report.nsr_mechanical</code>)</span></div>'], m.label)];
    html = [html render_dash_group(present_metrics(m.metrics, limits), 'mech', '', '', ...
        limits, csv_table, use_iso, iso_map)];

    t = criterion_option(crit.thermal);
    html = [html sprintf(['<div class="dash-group-label th"><span class="dot"></span><span class="t">Thermal</span>' ...
        '<span class="s">applied: %s (<code>report.nsr_thermal</code>)</span></div>'], t.label)];
    html = [html '<p class="crit-note">The ITRUSST thermal criteria are alternatives: one met criterion suffices. ' ...
        'The verdict uses the configured criterion only. Tick the others to inspect them; this does not change the verdict.</p>'];
    opts = crit.thermal.options;
    html = [html nsr_crit_boxes(opts, {t.key}, t.key, 'th-')];
    for i = 1:numel(opts)
        o = opts(i);
        is_applied = strcmp(o.key, t.key);
        if is_applied
            tag = '<span class="crit-tag">applied</span>'; hid = '';
        else
            tag = '<span class="crit-tag off">inspection only</span>'; hid = ' hidden';
        end
        html = [html sprintf(['<div class="crit-group" data-group="th-%s"%s>' ...
            '<div class="crit-head"><b>%s</b> <span>%s</span> %s</div>'], o.key, hid, o.label, o.rule, tag)]; %#ok<AGROW>
        keys = present_metrics(o.metrics, limits);
        if isempty(keys)
            html = [html '<p class="placeholder">Not available for this medium.</p>']; %#ok<AGROW>
        else
            html = [html render_dash_group(keys, 'th', '', '', limits, csv_table, use_iso, iso_map)]; %#ok<AGROW>
        end
        html = [html '</div>']; %#ok<AGROW>
    end
    html = [html '<p class="safety-footnote">NSR levels per ITRUSST consensus ' ...
            '(Aubry et al., 2025, Table 1; ' ...
            '<a href="https://doi.org/10.1016/j.brs.2025.10.007">DOI: 10.1016/j.brs.2025.10.007</a>). ' ...
            'The levels are not safety limits per se. ' ...
            'Always refer to current community guidelines when interpreting values and allow for uncertainty about simulated outcomes. ' ...
            'Green: &lt; 50% of the level. Amber: 50&ndash;100%. Red: above the level. ' ...
            'Temperatures are shown as rises in &deg;C.</p>'];
    html = [html '</section>'];
end

function html = build_other_metrics(csv_table, parameters, is_layered)
% Exposure metrics outside the NSR verdict, in groups with tick boxes; the
% groups in report.other_metrics are shown when the report opens.
    limits = get_risk_limits(is_layered, csv_table, report_temp_0(parameters));
    [use_iso, iso_map] = local_cem43_iso(parameters);
    crit = nsr_criteria(parameters, is_layered);
    groups = crit.other.groups;
    keep = arrayfun(@(g) ~isempty(present_metrics(g.metrics, limits)), groups);
    groups = groups(keep);

    html = '<section class="report-section" id="other">';
    html = [html '<h2>Other exposure metrics</h2>'];
    if isempty(groups)
        html = [html '<p class="placeholder">No additional metrics.</p></section>'];
        return
    end
    html = [html '<p class="crit-note">Shown for reference; not used for the NSR verdict. ' ...
        'Groups shown at opening: <code>report.other_metrics</code>.</p>'];
    html = [html nsr_crit_boxes(groups, crit.other.shown, '', 'o-')];
    for i = 1:numel(groups)
        g = groups(i);
        keys = present_metrics(g.metrics, limits);
        info_limits = limits;
        for k = 1:numel(keys)
            % not the applied criterion here: informational, ITRUSST level kept for the tooltip
            if isfinite(info_limits.(keys{k}).limit)
                info_limits.(keys{k}).nsr_level = info_limits.(keys{k}).limit;
                info_limits.(keys{k}).limit = Inf;
            end
        end
        hid = '';
        if ~any(strcmp(g.key, crit.other.shown)); hid = ' hidden'; end
        scale_note = '';
        if ~any(cellfun(@(k) isfield(info_limits.(k), 'nsr_level'), keys))
            scale_note = ' <span>bars: share of the highest value in this group</span>';
        end
        html = [html sprintf('<div class="crit-group" data-group="o-%s"%s><div class="crit-head"><b>%s</b>%s</div>', ...
            g.key, hid, g.label, scale_note)]; %#ok<AGROW>
        html = [html render_bullet_rows(keys, info_limits, csv_table, use_iso, iso_map) '</div>']; %#ok<AGROW>
    end
    html = [html '</section>'];
end

function o = criterion_option(c)
% The option struct of the applied criterion of one category.
    o = c.options(strcmp({c.options.key}, c.applied));
end

function keys = present_metrics(metrics, limits)
% Metric names that exist in the limits of this medium.
    keys = metrics(isfield(limits, metrics));
end

function s = metric_label_html(name, info)
% Card / banner label as HTML (risk_label_html); name kept for metric-specific labels.
    s = risk_label_html(info.label);   % MItc -> MI<sub>tc</sub>
end

function html = render_bullet_rows(keys, limits, csv_table, use_iso, iso_map)
% Bullet rows for Other exposure metrics: the bar runs against the ITRUSST level
% (tick) when the metric has one (info.nsr_level), else against the highest
% value in the group. Values in ink; no status colour (not part of the verdict).
    vals = nan(1, numel(keys));
    for i = 1:numel(keys)
        col = keys{i};
        if use_iso && isfield(iso_map, col); col = iso_map.(col); end
        if ~isempty(csv_table) && ismember(col, csv_table.Properties.VariableNames)
            v = csv_table.(col);
            if isnumeric(v) && ~isempty(v); vals(i) = double(v(end)); end
        end
    end
    gmax = max(vals(isfinite(vals)));
    html = '<div class="bullet-rows">';
    for i = 1:numel(keys)
        info = limits.(keys{i}); v = vals(i);
        has_level = isfield(info, 'nsr_level') && isfinite(info.nsr_level);
        if ~isfinite(v)
            track = '<span class="bullet-track none"></span>';
            val = '&mdash;'; note = 'no data';
        else
            if has_level
                scale = max(info.nsr_level, v);
                tick = sprintf('<span class="bullet-level" style="left:%.1f%%"></span>', 100 * info.nsr_level / scale);
                note = sprintf('ITRUSST level %.3g %s (not applied)', info.nsr_level, html_utils.escape(info.unit));
            else
                scale = gmax; tick = ''; note = '';   % group heading explains the scale
            end
            w = 0;
            if scale > 0; w = max(0.5, 100 * v / scale); end
            track = sprintf('<span class="bullet-track"><span class="bullet-fill" style="width:%.1f%%"></span>%s</span>', w, tick);
            val = sprintf('%.3g <span class="u">%s</span>', v, html_utils.escape(info.unit));
        end
        html = [html sprintf(['<div class="bullet-row tip"><span class="bullet-label">%s</span>%s' ...
            '<span class="bullet-value">%s</span><span class="bullet-note">%s</span>' ...
            '<div class="tip-pop">%s</div></div>'], metric_label_html(keys{i}, info), track, val, note, ...
            metric_tooltip(keys{i}, info))]; %#ok<AGROW>
    end
    html = [html '</div>'];
end

function html = render_dash_group(keys, dom_class, title, subtitle, limits, csv_table, use_iso, iso_map)
% Render one labelled subgroup (acoustic or thermal) of safety tiles, each
% with a value, NSR meter + limit tick, hover tooltip, and over-limit flag.
    html = '';
    if isempty(keys); return; end
    if ~isempty(title)
        html = sprintf(['<div class="dash-group-label %s"><span class="dot"></span>' ...
            '<span class="t">%s</span><span class="s">%s</span></div>'], dom_class, title, subtitle);
    end
    html = [html '<div class="safety-grid">'];
    for i = 1:numel(keys)
        name = keys{i};
        info = limits.(name);
        csv_name = name;
        if use_iso && isfield(iso_map, name)
            csv_name = iso_map.(name);
        end
        value = NaN; display_unit = info.unit;
        if ~isempty(csv_table) && ismember(csv_name, csv_table.Properties.VariableNames)
            val = csv_table.(csv_name);
            if isnumeric(val) && ~isempty(val)
                value = val(end);
            end
        end
        color = risk_color(value, info.limit, risk_floor(info));
        % status: border colour; near/above also in words (not colour alone)
        switch color
            case 'amber', status_txt = ' &middot; <span class="risk-status">near level</span>';
            case 'red',   status_txt = ' &middot; <span class="risk-status">above level</span>';
            otherwise,    status_txt = '';
        end
        html = [html sprintf('<div class="safety-card safety-%s tip">', color)]; %#ok<AGROW>
        html = [html sprintf('<div class="safety-label"><span>%s</span><span class="safety-q">?</span></div>', ...
            metric_label_html(name, info))]; %#ok<AGROW>
        if isnan(value)
            html = [html '<div class="safety-value">N/A</div><div class="risk-limit">No data</div>']; %#ok<AGROW>
        else
            html = [html sprintf('<div class="safety-value">%.3g</div>', value)]; %#ok<AGROW>
            if isinf(info.limit)
                html = [html sprintf('<div class="risk-limit">%s informational</div>', html_utils.escape(display_unit))]; %#ok<AGROW>
            else
                html = [html sprintf('<div class="risk-limit">level %.3g %s%s</div>', info.limit, ...
                    html_utils.escape(display_unit), status_txt)]; %#ok<AGROW>
                pct = risk_fraction(value, info);
                html = [html sprintf(['<div class="safety-bar-track">' ...
                    '<div class="safety-bar" data-pct="%.0f" style="width:%.0f%%"></div>' ...
                    '<span class="safety-bar-limit" style="left:100%%"></span></div>'], pct, pct)]; %#ok<AGROW>
            end
        end
        html = [html sprintf('<div class="tip-pop">%s</div>', metric_tooltip(name, info))]; %#ok<AGROW>
        html = [html '</div>']; %#ok<AGROW>
    end
    html = [html '</div>'];
end

function [use_iso, iso_map] = local_cem43_iso(parameters)
% Whether to read the ISO CEM43 CSV variants, plus the column-name remap.
% BabelBrain thermal runs have no ISO maps (NaN), so they always use CEM43
% (load_parameters warns and resets thermal.cem43_iso for them).
    use_iso = isfield(parameters, 'thermal') && isfield(parameters.thermal, 'cem43_iso') ...
        && parameters.thermal.cem43_iso == 1 ...
        && ~(isfield(parameters, 'thermal_backend') && strcmpi(parameters.thermal_backend, 'babelbrain'));
    iso_map = struct('CEM43_brain', 'CEM43iso_brain', ...
                     'CEM43_skull', 'CEM43iso_skull', ...
                     'CEM43_skin',  'CEM43iso_skin');
end

function s = metric_tooltip(name, info)
% Short definition shown on hover for each safety tile.
    switch name
        case 'MI_tc',    d = '<b>MI<sub>tc</sub></b> &mdash; transcranial mechanical index: peak over intracranial voxels (p<sub>neg</sub>/&radic;f).';
        case 'MI_brain', d = '<b>MI (brain)</b> &mdash; mechanical index within brain tissue.';
        case 'MI_skull', d = '<b>MI (skull)</b> &mdash; mechanical index within bone.';
        case 'MI_skin',  d = '<b>MI (skin)</b> &mdash; mechanical index within skin/scalp.';
        case 'TIC',      d = ['<b>TIC</b> &mdash; cranial Thermal Index, W<sub>0</sub>/(40&middot;D<sub>eq</sub>) per IEC&nbsp;62359; ' ...
                             'D<sub>eq</sub> = beam diameter at the outer skull surface (ITRUSST), W<sub>0</sub> modelled from the source ' ...
                             '(not measured), averaged over at most 30&nbsp;s. Limit: highest TI within the ITRUSST exposure-time levels for this protocol.'];
        case 'Isppa',       d = '<b>I<sub>SPPA</sub></b> &mdash; spatial-peak pulse-average intensity (global).';
        case 'Isppa_brain', d = '<b>I<sub>SPPA</sub> (brain)</b> &mdash; spatial-peak pulse-average intensity in brain.';
        case 'Isppa_skull', d = '<b>I<sub>SPPA</sub> (skull)</b> &mdash; spatial-peak pulse-average intensity in bone.';
        case 'Isppa_skin',  d = '<b>I<sub>SPPA</sub> (skin)</b> &mdash; spatial-peak pulse-average intensity in skin.';
        case 'maxT_brain', d = '<b>T<sub>max</sub> (brain)</b> &mdash; peak absolute temperature in brain.';
        case 'maxT_skull', d = '<b>T<sub>max</sub> (skull)</b> &mdash; peak absolute temperature in bone.';
        case 'maxT_skin',  d = '<b>T<sub>max</sub> (skin)</b> &mdash; peak absolute temperature in skin.';
        case 'riseT_brain', d = '<b>&Delta;T (brain)</b> &mdash; rise above the per-tissue baseline (temp<sub>0</sub>).';
        case 'riseT_skull', d = '<b>&Delta;T (skull)</b> &mdash; rise above the per-tissue baseline (temp<sub>0</sub>).';
        case 'riseT_skin',  d = '<b>&Delta;T (skin)</b> &mdash; rise above the per-tissue baseline (temp<sub>0</sub>).';
        case 'riseT37_brain', d = '<b>&Delta;T vs 37&deg;C (brain)</b> &mdash; rise above a fixed 37&deg;C start (T<sub>max</sub>&minus;37); the ITRUSST 39&deg;C criterion as a rise.';
        case 'riseT37_skull', d = '<b>&Delta;T vs 37&deg;C (skull)</b> &mdash; rise above a fixed 37&deg;C start (T<sub>max</sub>&minus;37); the ITRUSST 39&deg;C criterion as a rise.';
        case 'riseT37_skin',  d = '<b>&Delta;T vs 37&deg;C (skin)</b> &mdash; rise above a fixed 37&deg;C start (T<sub>max</sub>&minus;37); the ITRUSST 39&deg;C criterion as a rise.';
        case 'CEM43_brain', d = '<b>CEM43 (brain)</b> &mdash; cumulative equivalent minutes at 43&deg;C.';
        case 'CEM43_skull', d = '<b>CEM43 (skull)</b> &mdash; cumulative thermal dose in bone.';
        case 'CEM43_skin',  d = '<b>CEM43 (skin)</b> &mdash; cumulative thermal dose in skin.';
        otherwise, d = sprintf('<b>%s</b>', html_utils.escape(info.label));
    end
    if isinf(info.limit) && isfield(info, 'nsr_level')
        s = sprintf('%s<span class="lh">ITRUSST level %.3g %s; not the applied criterion (report.nsr_mechanical)</span>', ...
            d, info.nsr_level, html_utils.escape(info.unit));
    elseif isinf(info.limit)
        s = [d '<span class="lh">informational &mdash; no hard ITRUSST limit</span>'];
    else
        s = sprintf('%s<span class="lh">ITRUSST limit: %.3g %s</span>', d, info.limit, html_utils.escape(info.unit));
    end
end

function html = build_safety_banner(csv_table, parameters, is_layered)
% Verdict against the configured ITRUSST criteria (report.nsr_mechanical,
% report.nsr_thermal): one result per category. A criterion above its level
% means 'inspect NSR adherence', not a failed safety check.
    limits = get_risk_limits(is_layered, csv_table, report_temp_0(parameters));
    [use_iso, iso_map] = local_cem43_iso(parameters);
    crit = nsr_criteria(parameters, is_layered);
    m = criterion_option(crit.mechanical);
    t = criterion_option(crit.thermal);
    getval = @(k) nsr_csv_value(csv_table, k, use_iso, iso_map);
    [ms, mtxt] = nsr_status(m, limits, getval);
    [ts, ttxt] = nsr_status(t, limits, getval);
    sub = sprintf('Mechanical: %s. Thermal: %s.', mtxt, ttxt);

    if any(strcmp({ms, ts}, 'notmet'))
        cls = 'review';
        glyph = '<svg viewBox="0 0 24 24" fill="none"><circle cx="10.5" cy="10.5" r="6.5" stroke="currentColor" stroke-width="2.2"/><path d="m15.5 15.5 5 5" stroke="currentColor" stroke-width="2.4" stroke-linecap="round"/><path d="M10.5 7.5v3.5" stroke="currentColor" stroke-width="2" stroke-linecap="round"/><circle cx="10.5" cy="13.4" r="1.1" fill="currentColor"/></svg>';
        title = 'Above the applied ITRUSST NSR level: inspect NSR adherence';
        if strcmp(ts, 'notmet')
            met = {};
            for i = 1:numel(crit.thermal.options)
                o = crit.thermal.options(i);
                if strcmp(o.key, t.key); continue; end
                if strcmp(nsr_status(o, limits, getval), 'met')
                    met{end+1} = lower_first(o.label); %#ok<AGROW>
                end
            end
            if ~isempty(met)
                sub = [sub sprintf([' Other ITRUSST thermal criteria met: %s. The consensus accepts any one ' ...
                    'criterion; this verdict follows the configured one (<code>report.nsr_thermal</code>).'], strjoin(met, ', '))];
            end
        end
        sub = [sub ' This is not by itself a failed safety check; the levels are not safety limits per se.'];
    elseif all(strcmp({ms, ts}, 'na'))
        cls = 'review'; glyph = '';
        title = 'NSR status not determined';
    elseif any(strcmp({ms, ts}, 'na'))
        cls = 'pass'; glyph = '';
        title = 'Within the evaluated ITRUSST non-significant-risk levels';
    else
        cls = 'pass'; glyph = '';   % no tick: the green banner and the tally carry the verdict
        title = 'Within ITRUSST non-significant-risk levels';
    end
    no_glyph = '';
    if isempty(glyph), no_glyph = ' no-glyph'; end
    html = sprintf('<div class="verdict %s%s">', cls, no_glyph);
    if ~isempty(glyph)
        html = [html sprintf('<div class="glyph">%s</div>', glyph)];
    end
    html = [html sprintf('<div><h2>%s</h2><p>%s</p></div>', html_utils.escape(title), sub)];
    html = [html '<div class="tally">' tally_box(ms, 'Mechanical') tally_box(ts, 'Thermal') '</div></div>'];
end

function v = nsr_csv_value(csv_table, name, use_iso, iso_map)
% Last value of a metric column (ISO CEM43 column when selected), NaN if absent.
    v = NaN;
    if use_iso && isfield(iso_map, name); name = iso_map.(name); end
    if ~isempty(csv_table) && ismember(name, csv_table.Properties.VariableNames)
        c = csv_table.(name);
        if isnumeric(c) && ~isempty(c); v = double(c(end)); end
    end
end

function s = tally_box(status, label)
    switch status
        case 'met',    s = sprintf('<div class="t g crit"><div class="n">Met</div><div class="l">%s</div></div>', label);
        case 'notmet', s = sprintf('<div class="t r crit"><div class="n">Above</div><div class="l">%s</div></div>', label);
        otherwise,     s = sprintf('<div class="t na crit"><div class="n">N/A</div><div class="l">%s</div></div>', label);
    end
end

function s = lower_first(s)
% Lower-case the first letter unless the word is an acronym (MI, TIC, CEM43).
    if numel(s) > 1 && ~isstrprop(s(2), 'upper'); s(1) = lower(s(1)); end
end

%% ========================================================================
%  SECTION BUILDERS
%  ========================================================================

function html = build_header(subject_id, medium, affix, parameters, is_layered)
    html = '<section class="report-section" id="header">';
    if is_layered
        html = [html '<h1>PRESTUS Simulation Report</h1>'];
    else
        html = [html '<h1>PRESTUS Free-water Report</h1>'];
    end
    html = [html '<table class="info-table">'];
    html = [html sprintf('<tr><th>Subject</th><td>sub-%03d</td></tr>', subject_id)];
    html = [html sprintf('<tr><th>Medium</th><td>%s</td></tr>', ...
        html_utils.escape(medium_label(medium, is_layered && pct_skull_mapped(parameters))))];
    if ~isempty(affix)
        html = [html sprintf('<tr><th>Affix</th><td>%s</td></tr>', html_utils.escape(affix))];
    end
    html = [html sprintf('<tr><th>Generated</th><td>%s</td></tr>', datestr(now, 'yyyy-mm-dd HH:MM:SS'))];
    [prestus_v, prestus_detail] = get_prestus_version(parameters);
    if ~isempty(prestus_v)
        if ~isempty(prestus_detail), prestus_v = sprintf('%s (%s)', prestus_v, prestus_detail); end
        html = [html sprintf('<tr><th>PRESTUS version</th><td>%s</td></tr>', html_utils.escape(prestus_v))];
    end
    kwave_v = get_kwave_version(parameters);
    if ~isempty(kwave_v)
        html = [html sprintf('<tr><th>k-Wave version</th><td>%s</td></tr>', html_utils.escape(kwave_v))];
    end
    if isfield(parameters, 'output_dir')
        html = [html sprintf('<tr><th>Output dir</th><td>%s</td></tr>', html_utils.escape(parameters.io.dir_output))];
    end
    html = [html '</table>'];
    html = [html '</section>'];
end

function html = build_methods_boilerplate(parameters, is_layered, csv_table)
% Build a CC0-licensed, fMRIPrep-style methods boilerplate aligned with
% ITRUSST standardised reporting guidelines (Martin et al., 2024,
% Brain Stimulation 17:607-615; DOI:10.1016/j.brs.2024.04.013).
%
% Terminology strictly follows ITRUSST conventions:
%   - "pulse duration (PD)", "pulse repetition interval (PRI)",
%     "pulse repetition frequency (PRF)", "pulse train"  (not "burst")
%   - MI_tc for transcranial mechanical index
%   - I_SPPA and I_SPTA for intensity parameters
%   - DC = PD/PRI × 100% (only for rectangular pulses)
%
% The generated text is released under CC0 1.0 and may be copied
% verbatim into manuscript Methods sections.

    % --- inline helpers ---
    function s = detect_mri_sequence(params)
        % Infer MRI sequence label from path field names in parameters.paths.
        % Returns a string like 'T1-weighted' or 'T2-weighted'.
        s = 'MRI';  % safe fallback
        if ~isfield(params, 'paths'); return; end
        flds = fieldnames(params.paths);
        has_t2 = any(~cellfun(@isempty, regexpi(flds, 'T2', 'once')));
        has_t1 = any(~cellfun(@isempty, regexpi(flds, 'T1', 'once')));
        if has_t2 && ~has_t1
            s = 'T2-weighted MRI';
        elseif has_t1
            s = 'T1-weighted MRI';
        end
    end
    function s = fmt(val, fmtstr, fallback)
        if isnumeric(val) && isscalar(val) && ~isnan(val)
            s = sprintf(fmtstr, val);
        else
            s = fallback;
        end
    end
    function s = build_timing_sentence(Nt, dt_us, dur_us, ppw, cfl, ref_sos, ...
                                        gx_mm, gy_mm, gz_mm, grid_res_mm)
        % Compose the temporal-discretisation sentence for the methods block.
        % Any unavailable (NaN) value is omitted gracefully.
        parts = {};

        % Grid domain extent (mm)
        if ~isnan(gx_mm) && ~isnan(gy_mm) && ~isnan(gz_mm)
            parts{end+1} = sprintf('total grid extent: %.0f&#8201;&#215;&#8201;%.0f&#8201;&#215;&#8201;%.0f&#8201;mm', ...
                gx_mm, gy_mm, gz_mm);
        end

        % Spatial sampling
        if ~isnan(ppw)
            if ~isnan(grid_res_mm)
                parts{end+1} = sprintf('%.1f points per wavelength at %.2g&#8201;mm resolution', ...
                    ppw, grid_res_mm);
            else
                parts{end+1} = sprintf('%.1f points per wavelength', ppw);
            end
        end

        % Temporal discretisation
        if ~isnan(Nt) && ~isnan(dt_us)
            parts{end+1} = sprintf('%d time steps of %.2f&#8201;&#956;s', Nt, dt_us);
        end
        if ~isnan(dur_us)
            parts{end+1} = sprintf('total simulation duration %.1f&#8201;&#956;s', dur_us);
        end

        % CFL and reference sound speed
        if ~isnan(cfl)
            if ~isnan(ref_sos)
                parts{end+1} = sprintf('CFL&#8201;=&#8201;%.2f (reference sound speed: %.0f&#8201;m/s)', ...
                    cfl, ref_sos);
            else
                parts{end+1} = sprintf('CFL&#8201;=&#8201;%.2f', cfl);
            end
        end

        if isempty(parts)
            s = '';
        else
            s = ['Simulation parameters: ' strjoin(parts, '; ') '. '];
        end
    end
    function v = csv_num(tbl, col)
        % Read a scalar numeric from csv_table; return NaN if unavailable.
        v = NaN;
        if ~isempty(tbl) && istable(tbl) && ismember(col, tbl.Properties.VariableNames)
            raw = tbl.(col);
            if isnumeric(raw) && ~isempty(raw)
                v = raw(1);
            end
        end
    end
    function s = fmt_pml(val)
        % Format PML size for report: scalar → '%d', vector → '[a b c]', non-numeric → as-is
        if isnumeric(val) && isscalar(val) && ~isnan(val)
            s = sprintf('%d', val);
        elseif isnumeric(val) && ~any(isnan(val))
            s = ['[' strtrim(num2str(val)) ']'];
        elseif ischar(val) || isstring(val)
            s = char(val);
        else
            s = '?';
        end
    end
    p  = @(text) sprintf('<p>%s</p>\n', text);
    b  = @(text) sprintf('<strong>%s</strong>', text);
    em = @(text) sprintf('<em>%s</em>', text);

    % ------------------------------------------------------------------ %
    %  Collect parameters
    % ------------------------------------------------------------------ %
    grid_res  = safe_field(parameters.grid, 'resolution_mm', NaN);
    n_dims    = safe_field(parameters.grid, 'n_dims', 3);
    pml       = safe_field(parameters.grid, 'pml_size_effective', ...
                  safe_field(parameters.grid, 'pml_size', NaN));
    code_type = safe_field(parameters.simulation, 'code_type', 'MATLAB');

    % Grid timing & discretisation (written by acoustic_analysis into the CSV)
    sim_Nt      = csv_num(csv_table, 'sim_Nt');
    sim_dt_us   = csv_num(csv_table, 'sim_dt_us');
    sim_dur_us  = csv_num(csv_table, 'sim_duration_us');
    sim_ppw     = csv_num(csv_table, 'sim_ppw');
    sim_cfl     = csv_num(csv_table, 'sim_cfl');
    sim_ref_sos = csv_num(csv_table, 'sim_ref_sound_speed_mps');
    sim_gx_mm   = csv_num(csv_table, 'sim_grid_x_mm');
    sim_gy_mm   = csv_num(csv_table, 'sim_grid_y_mm');
    sim_gz_mm   = csv_num(csv_table, 'sim_grid_z_mm');

    % Transducer (first element)
    td       = parameters.transducer(1);
    freq_hz  = safe_field(td, 'freq_hz', NaN);
    freq_khz = fmt(freq_hz / 1e3, '%.0f', '?');
    td_type  = safe_field(td, 'type', '');
    td_name  = safe_field(td, 'name', '');
    n_elem   = NaN;  curv_mm = NaN;  ap_mm = NaN;
    if ~isempty(td_type) && isfield(td, td_type)
        n_elem  = safe_field(td.(td_type), 'elem_n',           NaN);
        curv_mm = safe_field(td.(td_type), 'curv_radius_mm',   NaN);
        ap_mm   = safe_field(td.(td_type), 'aperture_diameter_mm', NaN);
    end
    focal_mm = safe_field(td, 'focal_distance_bowl', NaN);

    % Tissue layers
    if is_layered && isfield(parameters, 'layers')
        layer_names  = fieldnames(parameters.layers);
        tissue_list  = strrep(strjoin(layer_names, ', '), '_', ' ');
        n_layers     = numel(layer_names);
    else
        tissue_list  = '';
        n_layers     = 0;
    end

    % Thermal / pulse timing
    run_thermal = isfield(parameters, 'modules') && ...
                  isfield(parameters.modules, 'run_heating_sims') && ...
                  parameters.modules.run_heating_sims;

    pd_val = NaN; pri_val = NaN; ptd_val = NaN; ptri_val = NaN;
    if isfield(parameters, 'thermal')
        th      = parameters.thermal;
        pd_val  = safe_field(th, 'pd',   NaN);
        pri_val = safe_field(th, 'pri',  NaN);
        ptd_val = safe_field(th, 'ptd',  NaN);
        ptri_val= safe_field(th, 'ptri', NaN);
    end
    pd_ms   = fmt(pd_val  * 1e3, '%.3g', '?');
    pri_ms  = fmt(pri_val * 1e3, '%.3g', '?');
    prf_hz  = fmt(1 / pri_val,   '%.3g', '?');
    ptd_s   = fmt(ptd_val,       '%.3g', '?');
    ptri_s  = fmt(ptri_val,      '%.3g', '?');
    if ~isnan(pd_val) && ~isnan(pri_val) && pri_val > 0
        dc_pct = fmt(pd_val / pri_val * 100, '%.1f', '?');
    else
        dc_pct = '?';
    end

    % Acoustic / thermal backend
    use_babelbrain_acoustic  = isfield(parameters, 'acoustic_backend') && ...
                               strcmpi(parameters.acoustic_backend, 'babelbrain');
    use_babelbrain_thermal   = isfield(parameters, 'thermal_backend') && ...
                               strcmpi(parameters.thermal_backend, 'babelbrain');
    use_jwave_acoustic       = isfield(parameters, 'acoustic_backend') && ...
                               strcmpi(parameters.acoustic_backend, 'jwave');

    jw_solver      = '';
    jw_fd_accuracy = NaN;
    jw_compute     = '';
    if use_jwave_acoustic && isfield(parameters, 'jwave')
        jw = parameters.jwave;
        if isfield(jw, 'solver') && ~isempty(jw.solver)
            jw_solver = jw.solver;
        end
        if isfield(jw, 'fd_accuracy') && ~isempty(jw.fd_accuracy)
            jw_fd_accuracy = jw.fd_accuracy;
        end
        % Resolve compute backend: explicit use_gpu flag or auto-detect hint
        if isfield(jw, 'use_gpu')
            if isequal(jw.use_gpu, true) || isequal(jw.use_gpu, 1)
                jw_compute = 'GPU (CUDA)';
            elseif isequal(jw.use_gpu, false) || isequal(jw.use_gpu, 0)
                jw_compute = 'CPU';
            end
        end
    end

    bb_ppw    = '';
    bb_preset = '';
    bb_gpu    = '';
    bb_ct_mapping = '';
    bb_qcorr      = [];     % resolved below: run_babelbrain_case uses 1.0 (non-CT) / BabelBrain's 3.0 (CT)
    bb_water_cal  = true;
    if use_babelbrain_acoustic && isfield(parameters, 'babelbrain')
        bb = parameters.babelbrain;
        if isfield(bb, 'ppw') && ~isempty(bb.ppw)
            bb_ppw = fmt(bb.ppw, '%d', '');
        end
        if isfield(bb, 'tx_system') && ~isempty(bb.tx_system) && ~strcmp(bb.tx_system, 'PRESTUS')
            bb_preset = html_utils.escape(bb.tx_system);
        end   % empty: the PRESTUS transducer geometry, no preset to name
        if isfield(bb, 'computing_backend')
            cb = bb.computing_backend;
            if ischar(cb) || isstring(cb); cb = lower(char(cb)); end
            switch cb
                case {1, 'cuda'};   bb_gpu = 'CUDA';
                case {2, 'opencl'}; bb_gpu = 'OpenCL';
                case {3, 'metal'};  bb_gpu = 'Metal (Apple Silicon)';
                case {4, 'cpu'};    bb_gpu = 'CPU';
            end
        end
        if isfield(bb, 'ct_mapping') && ~isempty(bb.ct_mapping)
            bb_ct_mapping = html_utils.escape(char(bb.ct_mapping));
        end
        if isfield(bb, 'q_correction') && isnumeric(bb.q_correction) && ...
                isscalar(bb.q_correction) && bb.q_correction > 0
            bb_qcorr = bb.q_correction;
        end
        if isfield(bb, 'water_amp_calibration')
            bb_water_cal = logical(bb.water_amp_calibration);
        end
    end
    if isempty(bb_qcorr)
        bb_qcorr = iff(isempty(bb_ct_mapping), 1.0, 3.0);
    end
    % Explicit element phases decide how BabelBrain is driven (see
    % babelbrain_wrapper: has_explicit_phases).
    bb_has_phases = isfield(td, 'annular') && isfield(td.annular, 'elem_phase_rad') && ...
                    ~isempty(td.annular.elem_phase_rad);

    % Software versions
    prestus_ver  = get_prestus_version(parameters);
    kw_ver       = get_kwave_version(parameters);
    kw_ver_str   = iff(~isempty(kw_ver),      sprintf('v%s ', kw_ver), '');
    bb_ver_str   = '';   % BabelBrain version not yet captured at runtime
    jw_ver_str   = '';   % j-Wave version not yet captured at runtime

    % pseudoCT
    use_pct    = pct_skull_mapped(parameters);
    pct_method = '';
    if use_pct
        pct_method = safe_field(parameters.pct, 'skull_mapping', 'unknown');
    end

    % ------------------------------------------------------------------ %
    %  1. Transducer and drive system
    % ------------------------------------------------------------------ %
    geom_parts = {};
    if ~isnan(curv_mm); geom_parts{end+1} = sprintf('radius of curvature: %.0f mm', curv_mm); end
    if ~isnan(ap_mm);   geom_parts{end+1} = sprintf('aperture diameter: %.0f mm', ap_mm);     end
    if ~isnan(focal_mm);geom_parts{end+1} = sprintf('nominal focal distance: %.0f mm', focal_mm); end
    geom_str = iff(~isempty(geom_parts), [' (' strjoin(geom_parts, '; ') ')'], '');

    if ischar(td_name) && ~isempty(td_name)
        td_name_str = sprintf(' (%s)', html_utils.escape(td_name));
    else
        td_name_str = '';
    end

    calib_str = '';
    if isfield(td, 'tx_calibration') && isstruct(td.tx_calibration)
        cal = tx_calibration_fields(td.tx_calibration);
    else
        cal = struct();
    end
    if isfield(cal, 'amp_kwave_calibrated')
        if cal.amp_kwave_calibrated
            calib_str = sprintf([' Element drive amplitude was calibrated against measured ' ...
                'free-water hydrophone profiles and scaled to an additional free-water ' ...
                'k-Wave simulation (R&sup2;=%.3f, focal-position error %.2f&#8201;mm).'], ...
                safe_field(cal, 'amp_kwave_r2', NaN), safe_field(cal, 'amp_kwave_focal_err_mm', NaN));
        elseif isfield(cal, 'amp_kwave_nearest_depth_mm') && isfinite(cal.amp_kwave_nearest_depth_mm)
            calib_str = sprintf([' Element drive amplitude was calibrated against measured ' ...
                'free-water hydrophone profiles using an analytical (O''Neil/Rayleigh) forward ' ...
                'model; it has not been calibrated against a free-water k-Wave simulation at this ' ...
                'depth (nearest k-Wave drive calibration at %.1f&#8201;mm: R&sup2;=%.3f, focal-position error ' ...
                '%.2f&#8201;mm).'], cal.amp_kwave_nearest_depth_mm, ...
                safe_field(cal, 'amp_kwave_r2', NaN), safe_field(cal, 'amp_kwave_focal_err_mm', NaN));
        else
            calib_str = [' Element drive amplitude was calibrated against measured free-water ' ...
                'hydrophone profiles using an analytical (O''Neil/Rayleigh) forward model; it ' ...
                'has not been calibrated against a free-water k-Wave simulation.'];
        end
    end

    if use_babelbrain_acoustic
        preset_str = iff(~isempty(bb_preset), sprintf(', BabelBrain preset %s', bb_preset), '');
        if bb_has_phases
            phase_str = ['Element drive phases from the free-water transducer calibration ' ...
                'were passed to BabelBrain as corrections relative to its geometric '        ...
                '(Rayleigh) focusing phases.'];
        else
            phase_str = 'Elements were driven with geometric (Rayleigh) focusing phases.';
        end
        para1 = sprintf([...
            '%s The transducer%s was a %s-element %s array operating at a centre ' ...
            'frequency of %s kHz%s. '                                              ...
            'The transducer geometry was specified via a named BabelBrain preset%s. ' ...
            '%s%s'],                                                                 ...
            b('Transducer and drive system.'),                                      ...
            td_name_str,                                                            ...
            fmt(n_elem, '%d', '?'), html_utils.escape(td_type),                    ...
            freq_khz, geom_str, preset_str, phase_str, calib_str);
    elseif use_jwave_acoustic
        para1 = sprintf([...
            '%s The transducer%s was a %s-element %s array operating at a centre ' ...
            'frequency of %s kHz%s. '                                              ...
            'The transducer was modelled within the k-Wave Toolbox '               ...
            '(Treeby &amp; Cox, 2010) using direct grid-point sources '            ...
            '(kWaveArray not supported with the jwave backend).%s'],                ...
            b('Transducer and drive system.'),                                      ...
            td_name_str,                                                            ...
            fmt(n_elem, '%d', '?'), html_utils.escape(td_type),                    ...
            freq_khz, geom_str, calib_str);
    else
        para1 = sprintf([...
            '%s The transducer%s was a %s-element %s array operating at a centre ' ...
            'frequency of %s kHz%s. '                                              ...
            'The transducer was modelled within the k-Wave Toolbox '               ...
            '(Treeby &amp; Cox, 2010) using the kWaveArray discrete source '       ...
            'approach (Wise et al., 2019).%s'],                                     ...
            b('Transducer and drive system.'),                                      ...
            td_name_str,                                                            ...
            fmt(n_elem, '%d', '?'), html_utils.escape(td_type),                    ...
            freq_khz, geom_str, calib_str);
    end

    % ------------------------------------------------------------------ %
    %  2. Simulation grid (in situ approach)
    % ------------------------------------------------------------------ %
    if is_layered
        medium_desc = sprintf(['a layered, subject-specific head model '       ...
            'comprising %d tissue compartments (%s)'], n_layers, tissue_list);
        seg_sentence = sprintf([' Tissue segmentation was derived from %s '    ...
            'using the SimNIBS ' em('charm') ' pipeline '                      ...
            '(Thielscher et al., 2015; Puonti et al., 2020).'],                 ...
            detect_mri_sequence(parameters));
    else
        medium_desc  = 'a homogeneous water medium (free-field reference condition)';
        seg_sentence = '';
    end

    skull_sentence = '';
    if is_layered && use_pct
        skull_sentence = sprintf([' Skull bone acoustic properties were '      ...
            'mapped from pseudo-CT Hounsfield unit values using the '           ...
            '%s approach.'],                                                    ...
            html_utils.escape(pct_method));
    end

    % Tissue properties sentence — state the values inline so the text stands
    % on its own when copied out of the report. BabelBrain receives the same
    % PRESTUS properties (run_babelbrain_case.py: _inject_prestus_materials),
    % except with ct_mapping, where BabelBrain derives skull properties itself.
    props_sentence = '';
    if is_layered && isempty(bb_ct_mapping)
        props_sentence = tissue_props_sentence(parameters, ...
            {'sound_speed', 'c',  '%.0f', '&#8201;m/s'; ...
             'density',     '&#961;', '%.0f', '&#8201;kg/m<sup>3</sup>'; ...
             'alpha_coeff', '&#945;<sub>0</sub>', '%.3g', '&#8201;dB/(MHz<sup>y</sup>&#8201;cm)'; ...
             'alpha_power', 'y',  '%.3g', ''}, ...
            'Tissue acoustic properties (sound speed c, density &#961;, and power-law attenuation &#945; = &#945;<sub>0</sub>f<sup>y</sup>) were');
        if isempty(props_sentence)
            props_sentence = [' Tissue acoustic properties (sound speed, density, ' ...
                'and power-law attenuation coefficient) were assigned per tissue compartment.'];
        end
    end

    if use_babelbrain_acoustic
        gpu_str = iff(~isempty(bb_gpu), sprintf(' Computation used the %s backend.', bb_gpu), '');
        % BabelBrain has no PRESTUS-side kgrid, so Nt/dt/CFL are not known here.
        % It simulates on its own grid (babelbrain.ppw is a floor, taken against
        % the slowest wave speed in BabelBrain's tables); write_babelbrain_input
        % resamples the PRESTUS mask onto that grid.
        grid_str = '';
        if isfield(parameters, 'grid') && isfield(parameters.grid, 'dims') && ...
                isfield(parameters.grid, 'resolution_mm') && numel(parameters.grid.dims) >= 3
            g_mm = parameters.grid.dims(1:3) * parameters.grid.resolution_mm;
            grid_str = sprintf(['The simulated domain measured ' ...
                '%.0f&#8201;&#215;&#8201;%.0f&#8201;&#215;&#8201;%.0f&#8201;mm. '], g_mm);
        end
        ppw_str = iff(~isempty(bb_ppw), sprintf('at least %s points per wavelength', bb_ppw), ...
                      'its own points-per-wavelength setting');
        bb_grid_sentence = sprintf([ ...
            '%sBabelBrain set its grid spacing to %s, relative to the slowest wave '     ...
            'speed in its internal material tables; the PRESTUS tissue mask '            ...
            '(%s&#8201;mm isotropic) was resampled to this grid by nearest-neighbour '   ...
            'interpolation, and the results were resampled back to the PRESTUS grid. '], ...
            grid_str, ppw_str, fmt(grid_res, '%.2g', '?'));

        bb_shear_on = isfield(parameters, 'babelbrain') && isfield(parameters.babelbrain, 'shear') && ...
            (ischar(parameters.babelbrain.shear) || isstring(parameters.babelbrain.shear)) && ...
            strcmpi(parameters.babelbrain.shear, 'prestus_elastic');
        if isempty(bb_ct_mapping) && bb_shear_on
            mat_prop_str = [ ...
                'Bone was modelled as an elastic solid with the shear wave speed, shear '    ...
                'attenuation and longitudinal attenuation of the PRESTUS elastic skull '     ...
                'model at the drive frequency, and BabelBrain&#x2019;s built-in material '   ...
                'table was replaced by the PRESTUS tissue properties listed below, so that ' ...
                'skull properties matched those of the k-Wave elastic solver. '];
        elseif isempty(bb_ct_mapping)
            mat_prop_str = [ ...
                'Bone was modelled as a fluid (shear wave speed set to zero), and '          ...
                'BabelBrain&#x2019;s built-in material table was replaced by the PRESTUS '    ...
                'tissue properties listed below (attenuation evaluated at the drive '        ...
                'frequency), so that tissue acoustics matched those used with the other '    ...
                'PRESTUS solvers. '];
        else
            mat_prop_str = sprintf([ ...
                'Bone was modelled as a fluid (shear wave speed set to zero). Skull '        ...
                'acoustic properties were derived by BabelBrain from pseudo-CT Hounsfield '  ...
                'units using its %s mapping. '], bb_ct_mapping);
        end
        mat_prop_str = [mat_prop_str sprintf([ ...
            'Bone attenuation was realised through BabelBrain&#x2019;s relaxation model '   ...
            '(quality-factor correction %.3g). '], bb_qcorr)];
        if bb_water_cal && bb_has_phases
            mat_prop_str = [mat_prop_str ...
                'Output pressure was scaled so that BabelBrain&#x2019;s free-water peak '   ...
                'matched an analytic Rayleigh&#8211;Sommerfeld solution for the same '      ...
                'element drive, removing a solver-dependent amplitude bias. '];
        end

        para2 = sprintf([...
            '%s '                                                                       ...
            'Acoustic pressure field propagation was modelled in 3D '                  ...
            'using BabelBrain %s(Pichardo, 2023), which solves the wave equation '     ...
            'with an explicit staggered-grid finite-difference time-domain method '    ...
            '(BabelViscoFDTD). '                                                        ...
            '%s%s'                                                                      ...
            'The medium was represented as %s.%s%s%s%s '                               ...
            'The method used to obtain ' em('in situ') ' exposure estimates '          ...
            'was full-wave acoustic simulation through the individual skull '           ...
            'and brain geometry.'],                                                     ...
            b(['Acoustic simulation and ' em('in situ') ' exposure estimates.']),       ...
            bb_ver_str,                                                                 ...
            bb_grid_sentence,                                                           ...
            mat_prop_str,                                                               ...
            medium_desc, seg_sentence, skull_sentence, props_sentence, gpu_str);
    elseif use_jwave_acoustic
        solver_str    = iff(~isempty(jw_solver),    html_utils.escape(jw_solver),    'helmholtz');
        % PML: jwave reads grid.pml_size; the resolved
        % thickness is recorded in grid.pml_size_effective by acoustic_stage.
        pml_str = fmt_pml(pml);
        solver_desc = 'frequency-domain Helmholtz (GMRES)';
        compute_str = iff(~isempty(jw_compute), sprintf(' Computation was performed on %s.', jw_compute), '');
        % j-Wave Helmholtz is frequency-domain: no time steps to report
        jw_timing_sentence = '';
        jw_window_sentence = '';
        para2 = sprintf([...
            '%s '                                                                        ...
            'Acoustic pressure field propagation was modelled in %dD '                  ...
            'using j-Wave %s(Stanziola et al., 2023), a JAX-based open-source '         ...
            'differentiable wave simulator. '                                            ...
            'The %s solver was used with single-precision (float32) arithmetic, '       ...
            'on a %s&#8201;mm isotropic Cartesian grid '                                ...
            '(perfectly matched layer thickness: %s grid points). %s%s%s'               ...
            'The medium was represented as %s.%s%s%s '                                  ...
            'The method used to obtain ' em('in situ') ' exposure estimates '           ...
            'was full-wave acoustic simulation through the individual skull '            ...
            'and brain geometry.'],                                                      ...
            b(['Acoustic simulation and ' em('in situ') ' exposure estimates.']),        ...
            n_dims,                                                                      ...
            jw_ver_str,                                                                  ...
            solver_desc,                                                                 ...
            fmt(grid_res, '%.2g', '?'),                                                 ...
            pml_str, jw_timing_sentence, jw_window_sentence, compute_str,               ...
            medium_desc, seg_sentence, skull_sentence, props_sentence);
    else
        % k-Wave pseudo-spectral time-domain
        timing_sentence = build_timing_sentence(sim_Nt, sim_dt_us, sim_dur_us, ...
                                                sim_ppw, sim_cfl, sim_ref_sos, ...
                                                sim_gx_mm, sim_gy_mm, sim_gz_mm, ...
                                                grid_res);
        para2 = sprintf([...
            '%s '                                                                   ...
            'Acoustic pressure field propagation was modelled in %dD '             ...
            'using the pseudospectral time-domain method implemented in the '       ...
            'k-Wave Toolbox %s(Treeby &amp; Cox, 2010), '                          ...
            'on a %s&#8201;mm isotropic Cartesian grid '                           ...
            '(perfectly matched layer: %s grid points). '                          ...
            '%s'                                                                    ...
            'Steady-state pressure was recorded over the final 3 wave periods. '   ...
            'The medium was represented as %s.%s%s%s '                             ...
            'The method used to obtain ' em('in situ') ' exposure estimates '      ...
            'was full-wave acoustic simulation through the individual skull '       ...
            'and brain geometry.'],                                                 ...
            b(['Acoustic simulation and ' em('in situ') ' exposure estimates.']),   ...
            n_dims,                                                                 ...
            kw_ver_str,                                                             ...
            fmt(grid_res, '%.2g', '?'),                                            ...
            fmt_pml(pml),                                                          ...
            timing_sentence,                                                       ...
            medium_desc, seg_sentence, skull_sentence, props_sentence);
    end

    % ------------------------------------------------------------------ %
    %  3. Pulse timing parameters
    % ------------------------------------------------------------------ %
    has_pulse_train = ~isnan(ptd_val) && ~isnan(ptri_val);

    dc_str = '';
    if ~strcmp(dc_pct, '?')
        dc_str = sprintf('; duty cycle: %s&#37;', dc_pct);
    end

    if ~strcmp(pd_ms, '?') && ~strcmp(pri_ms, '?')
        timing_prose = sprintf(['Pulses of %s&#8201;ms duration were delivered '   ...
            'at a pulse repetition frequency of %s&#8201;Hz '                      ...
            '(pulse repetition interval: %s&#8201;ms%s).'],                        ...
            pd_ms, prf_hz, pri_ms, dc_str);
    else
        timing_prose = 'Pulse timing parameters were not fully specified.';
    end

    if has_pulse_train
        timing_prose = [timing_prose sprintf([...
            ' Pulses were organised into pulse trains of %s&#8201;s duration '     ...
            'repeated every %s&#8201;s.'], ptd_s, ptri_s)];
    end

    para3 = [b('Pulse timing parameters.') ' ' timing_prose];

    % ------------------------------------------------------------------ %
    %  4. In situ exposure and safety metrics
    % ------------------------------------------------------------------ %
    if run_thermal
        thermal_limits_str = [...
            'MI<sub>tc</sub> &#8804; 1.9; &#916;T &#8804; 2&#8201;&#176;C; '   ...
            'T<sub>peak</sub> &#8804; 39&#8201;&#176;C; '                       ...
            'CEM43 &#8804; 2&#8201;min (brain), &#8804; 16&#8201;min (skull), ' ...
            '&#8804; 21&#8201;min (skin).'];
    else
        thermal_limits_str = 'MI<sub>tc</sub> &#8804; 1.9.';
    end
    para4 = sprintf([...
        '%s '                                                                   ...
        'The ' em('in situ') ' spatial-peak pulse-average intensity '          ...
        '(I<sub>SPPA</sub>) and the transcranial mechanical index '             ...
        '(MI<sub>tc</sub>) were derived from the simulated pressure fields. '   ...
        'Non-significant risk limits followed the ITRUSST consensus on '        ...
        'biophysical safety (Aubry et al., 2025): %s'],                         ...
        b([em('In situ') ' exposure and safety metrics.']), thermal_limits_str);

    % ------------------------------------------------------------------ %
    %  5. Thermal simulations (conditional)
    % ------------------------------------------------------------------ %
    use_cem43_iso = local_cem43_iso(parameters);

    para5 = '';
    if run_thermal
        if use_cem43_iso
            cem43_formula = [...
                'CEM43 was computed using the ISO&#8201;14708-3 / ITRUSST form: '    ...
                'CEM43 = &#8747; R<sup>(43&#8722;T)</sup> dt, '                    ...
                'where R&#8201;=&#8201;0 for T&#8201;&lt;&#8201;39&#8201;&#176;C '  ...
                '(and T<sub>max</sub>&#8201;&lt;&#8201;43&#8201;&#176;C), '         ...
                'R&#8201;=&#8201;0.25 for 39&#8201;&#8804;&#8201;T&#8201;&lt;&#8201;43&#8201;&#176;C '  ...
                '(and T<sub>max</sub>&#8201;&lt;&#8201;43&#8201;&#176;C), '         ...
                'R&#8201;=&#8201;0.5 for T&#8201;&#8805;&#8201;43&#8201;&#176;C '  ...
                'or where T<sub>max</sub>&#8201;&#8805;&#8201;43&#8201;&#176;C, '   ...
                'and CEM43&#8201;=&#8201;&#8734; once T&#8201;&#8805;&#8201;57&#8201;&#176;C '...
                '(ISO&#8201;14708-3:2017, Formula&#8201;1, valid for 39&#8211;57&#8201;&#176;C; '   ...
                'Aubry et al., 2025; Sapareto &amp; Dewey, 1984).'];
        elseif use_babelbrain_thermal
            cem43_formula = [...
                'CEM43 was computed as CEM = &#8747; R<sup>(43&#8722;T)</sup> dt, ' ...
                'where R&#8201;=&#8201;0.5 for T&#8201;&#8805;&#8201;43&#8201;&#176;C '  ...
                'and R&#8201;=&#8201;0.25 for T&#8201;&lt;&#8201;43&#8201;&#176;C '        ...
                '(Sapareto &amp; Dewey, 1984; Martin et al., 2024, Eq.&#8201;5).'];
        else
            cem43_formula = [...
                'CEM43 was computed as CEM = &#8747; R<sup>(43&#8722;T)</sup> dt, ' ...
                'where R&#8201;=&#8201;0.5 for T&#8201;&#8805;&#8201;43&#8201;&#176;C, '  ...
                'R&#8201;=&#8201;0.25 for 37&#8201;&#8804;&#8201;T&#8201;&lt;&#8201;43&#8201;&#176;C, ' ...
                'and R&#8201;=&#8201;0 for T&#8201;&lt;&#8201;37&#8201;&#176;C, as implemented in k-Wave&#x2019;s kWaveDiffusion ' ...
                '(Sapareto &amp; Dewey, 1984; Martin et al., 2024, Eq.&#8201;5).'];
        end
        if use_babelbrain_thermal
            thermal_solver_str = [...
                ' Thermal simulations were performed using BabelBrain&#x2019;s '   ...
                'GPU-accelerated Pennes bioheat equation solver '                   ...
                '(Pichardo, 2023; Pennes, 1948), operating on the same simulation ' ...
                'domain as the BabelBrain acoustic step.'];
        else
            thermal_solver_str = [...
                ' Temperature elevation and cumulative thermal dose (CEM43) '      ...
                'were estimated by solving the Pennes bioheat equation '           ...
                '(Pennes, 1948) over the full sonication protocol described above.'];
            if is_layered
                % absorption: the effective coefficient and fraction of every
                % tissue, and which of the two each tissue specifies
                [params_abs, absorption_spec] = effective_absorption(parameters);
                thermal_props = tissue_props_sentence(params_abs, ...
                    {'thermal_conductivity',   'k',         '%.3g', '&#8201;W/(m&#8201;K)'; ...
                     'specific_heat_capacity', 'C',         '%.0f', '&#8201;J/(kg&#8201;K)'; ...
                     'specific_heat',          'C',         '%.0f', '&#8201;J/(kg&#8201;K)'; ...
                     'perfusion',              'w<sub>b</sub>', '%.3g', '&#8201;kg/(m<sup>3</sup>&#8201;s)'; ...
                     'absorption_coeff',       '&#945;<sub>abs</sub>', '%.3g', '&#8201;dB/(cm&#8201;MHz<sup>y</sup>)'; ...
                     'absorption_fraction',    'a',         '%.2g', ''}, ...
                    ['Tissue thermal properties (thermal conductivity k, specific heat C, ' ...
                     'blood perfusion w<sub>b</sub>, acoustic absorption coefficient &#945;<sub>abs</sub> ' ...
                     'with the attenuation power law y, and absorbed fraction of attenuation a = &#945;<sub>abs</sub>/&#945;) were']);
                thermal_solver_str = [thermal_solver_str thermal_props absorption_spec];
            end
        end
        para5 = [b('Thermal simulations.') thermal_solver_str ' ' cem43_formula];
    end

    % ------------------------------------------------------------------ %
    %  Uncertainty variant: which bounds this run took, and their data set
    % ------------------------------------------------------------------ %
    [para_unc, unc_src, prestus_tag] = build_uncertainty_sentence(parameters);

    % ------------------------------------------------------------------ %
    %  0. Software (leads the block so the tool and version are cited)
    % ------------------------------------------------------------------ %
    prestus_ver_txt = iff(~isempty(prestus_ver), [html_utils.escape(prestus_ver) ' '], '');
    para0 = sprintf([...
        '%s Acoustic%s simulations were set up and run with PRESTUS %s'          ...
        '(PREprocessing &amp; Simulations for Transcranial Ultrasound Stimulation; ' ...
        '%s), an open-source MATLAB toolbox for '                                 ...
        'imaging-informed transcranial ultrasound simulation.'],                  ...
        b('Simulation software.'), iff(run_thermal, ' and thermal', ''), prestus_ver_txt, prestus_tag);

    % ------------------------------------------------------------------ %
    %  6. Simulated exposure values (same CSV columns as the dashboard)
    % ------------------------------------------------------------------ %
    para6 = build_exposure_results_sentence(csv_table, is_layered, run_thermal, use_cem43_iso);

    % ------------------------------------------------------------------ %
    %  7. Output spaces (MNI maps: layered media with NIfTI creation and io.save_MNI)
    % ------------------------------------------------------------------ %
    save_mni = is_layered && isfield(parameters, 'io') && ...
        should_save_output(parameters.io, 'save_MNI') && ...
        ~(isfield(parameters, 'modules') && isfield(parameters.modules, 'run_nifti_creation') && ...
          ~parameters.modules.run_nifti_creation);
    para7 = '';
    if save_mni
        simnibs_ver_txt = '';
        if isfield(parameters, 'simnibs_version') && ~isempty(parameters.simnibs_version) && ...
                ~strcmpi(parameters.simnibs_version, 'unknown')
            simnibs_ver_txt = [' ' html_utils.escape(char(parameters.simnibs_version))];
        end
        % SimNIBS resamples onto its templates/MNI152_T1_1mm.nii.gz, which is
        % FSL's MNI152_T1_1mm (shape, affine and data identical; checked for SimNIBS 4.1.0).
        para7 = sprintf([...
            '%s Output maps were written in the native T1-weighted image space '     ...
            'and, in addition, transformed to MNI space with the nonlinear '          ...
            'transformation estimated by SimNIBS%s ' em('charm') ' ('                 ...
            em('subject2mni') '), resampled onto the 1&#8201;mm FSL MNI ICBM 152 '    ...
            'non-linear 6th generation asymmetric template (Evans et al., 2012; '     ...
            'TemplateFlow ID: MNI152NLin6Asym).'],                                    ...
            b('Output spaces.'), simnibs_ver_txt);
    end

    % ------------------------------------------------------------------ %
    %  Assemble single text block
    % ------------------------------------------------------------------ %
    paras = {para0, para1, para2, para3, para4};
    if ~isempty(para_unc)
        paras{end+1} = [b('Uncertainty analysis.') ' ' para_unc];
    end
    if run_thermal
        paras{end+1} = para5;
    end
    if ~isempty(para7)
        paras{end+1} = para7;
    end
    if ~isempty(para6)
        paras{end+1} = [b('Simulated exposure.') ' ' para6];
    end
    txt = strjoin(cellfun(@(s) p(s), paras, 'UniformOutput', false), '');
    txt = ['<div class="methods-toolbar">' ...
           '<button type="button" class="filter-btn methods-copy" data-refs="0">Copy methods text</button>' ...
           '<button type="button" class="filter-btn methods-copy" data-refs="1">Copy text + references</button>' ...
           '<span class="methods-copy-status" aria-live="polite"></span>' ...
           '</div>' ...
           '<div class="boilerplate-text" id="methods-text">' txt '</div>'];

    % ------------------------------------------------------------------ %
    %  References block (expandable) + CC0 notice
    % ------------------------------------------------------------------ %
    ref_flags = struct( ...
        'use_babelbrain_acoustic', use_babelbrain_acoustic, ...
        'use_jwave_acoustic',      use_jwave_acoustic,      ...
        'use_kwave',               ~use_babelbrain_acoustic && ~use_jwave_acoustic, ...
        'is_layered',              is_layered,              ...
        'run_thermal',             run_thermal,             ...
        'use_cem43_iso',           run_thermal && use_cem43_iso, ...
        'use_babelbrain_thermal',  use_babelbrain_thermal,  ...
        'use_pct',                 use_pct,                 ...
        'save_mni',                save_mni);
    ref_flags.uncertainty = unc_src;   % [] unless this run is an uncertainty variant
    refs_html = build_references_block(ref_flags);

    if ~isempty(prestus_ver)
        prestus_ver_str = sprintf(' (PRESTUS %s)', prestus_ver);
    else
        prestus_ver_str = '';
    end
    cc0 = ['<div class="boilerplate-license">'                                 ...
        '<strong>License.</strong> '                                            ...
        sprintf('The above methods text was automatically generated by PRESTUS%s ', prestus_ver_str) ...
        'and conforms to ITRUSST standardised reporting (Martin et al., 2024). '...
        'It has been released under the '                                       ...
        '<a href="https://creativecommons.org/publicdomain/zero/1.0/" '        ...
        'target="_blank" rel="noopener">CC0 1.0 Universal</a> license '        ...
        'and may be copied verbatim into manuscript Methods sections.'          ...
        '</div>'];

    html = [txt refs_html cc0];
end

function html = build_references_block(f)
% Build an expandable <details> block listing all references cited in the
% methods boilerplate, showing only those relevant to the current run.

    % Each entry: {tag, full_text_html}
    % Always-present references
    refs = {};

    % PRESTUS itself (always cited; citation as given in README.md)
    refs{end+1} = ref( ...
        'Kosciessa et al., 2026', ...
        ['Kosciessa, J. Q., Chetverikov, A., Cornelissen, M., van der Zee, K., Carpino, E., Wimmers, M., Adelh&ouml;fer, N., Meijer, S., &amp; Verhagen, L. (2026). PRESTUS. ' ...
        '<em>Zenodo</em>. ' ...
        '<a href="https://doi.org/10.5281/zenodo.15095860" target="_blank" rel="noopener">https://doi.org/10.5281/zenodo.15095860</a>']);

    % Uncertainty variant: the data set of the bounds and the paper deriving the variants
    if isfield(f, 'uncertainty') && ~isempty(f.uncertainty)
        refs{end+1} = ref(f.uncertainty.dataset_short, f.uncertainty.dataset_html);
        refs{end+1} = ref(f.uncertainty.paper_short, f.uncertainty.paper_html);
    end

    % --- Acoustic solver ---
    if f.use_babelbrain_acoustic
        refs{end+1} = ref( ...
            'Pichardo, 2023', ...
            ['Pichardo, S. (2023). BabelBrain: An Open-Source Application for Prospective Modeling of Transcranial Focused Ultrasound for Neuromodulation Applications. ' ...
            '<em>IEEE Trans Ultrason Ferroelectr Freq Control</em>, <strong>70</strong>, 587&#8211;599. ' ...
            '<a href="https://doi.org/10.1109/TUFFC.2023.3274046" target="_blank" rel="noopener">https://doi.org/10.1109/TUFFC.2023.3274046</a>']);
    elseif f.use_jwave_acoustic
        refs{end+1} = ref( ...
            'Stanziola et al., 2023', ...
            ['Stanziola, A., Arridge, S. R., Cox, B. T., &amp; Treeby, B. E. (2023). j-Wave: An open-source differentiable wave simulator. ' ...
            '<em>SoftwareX</em>, <strong>22</strong>, 101338. ' ...
            '<a href="https://doi.org/10.1016/j.softx.2023.101338" target="_blank" rel="noopener">https://doi.org/10.1016/j.softx.2023.101338</a>']);
    end

    % k-Wave (always cited for transducer modelling; also the kwave backend)
    refs{end+1} = ref( ...
        'Treeby &amp; Cox, 2010', ...
        ['Treeby, B. E., &amp; Cox, B. T. (2010). k-Wave: MATLAB toolbox for the simulation and reconstruction of photoacoustic wave fields. ' ...
        '<em>J Biomed Opt</em>, <strong>15</strong>, 021314. ' ...
        '<a href="https://doi.org/10.1117/1.3360308" target="_blank" rel="noopener">https://doi.org/10.1117/1.3360308</a>']);

    if f.use_kwave
        refs{end+1} = ref( ...
            'Wise et al., 2019', ...
            ['Wise, E. S., Cox, B. T., Jaros, J., &amp; Treeby, B. E. (2019). Representing arbitrary acoustic source and sensor distributions in Fourier collocation methods. ' ...
            '<em>J Acoust Soc Am</em>, <strong>146</strong>, 278&#8211;288. ' ...
            '<a href="https://doi.org/10.1121/1.5116132" target="_blank" rel="noopener">https://doi.org/10.1121/1.5116132</a>']);
    end

    % Segmentation
    if f.is_layered
        refs{end+1} = ref( ...
            'Thielscher et al., 2015', ...
            ['Thielscher, A., Antunes, A., &amp; Saturnino, G. B. (2015). Field modeling for transcranial magnetic stimulation: A useful tool to understand the physiological effects of TMS? ' ...
            '<em>Proc IEEE EMBC</em>, 222&#8211;225. ' ...
            '<a href="https://doi.org/10.1109/EMBC.2015.7318340" target="_blank" rel="noopener">https://doi.org/10.1109/EMBC.2015.7318340</a>']);
        refs{end+1} = ref( ...
            'Puonti et al., 2020', ...
            ['Puonti, O., Van Leemput, K., Saturnino, G. B., Siebner, H. R., Madsen, K. H., &amp; Thielscher, A. (2020). Reproducible and automated T1-only segmentation of the brain and skull using the SimNIBS <em>charm</em> pipeline. ' ...
            '<em>NeuroImage</em>, <strong>204</strong>, 116237. ' ...
            '<a href="https://doi.org/10.1016/j.neuroimage.2019.116237" target="_blank" rel="noopener">https://doi.org/10.1016/j.neuroimage.2019.116237</a>']);
    end

    % MNI template of the MNI-space output maps
    if isfield(f, 'save_mni') && f.save_mni
        refs{end+1} = ref( ...
            'Evans et al., 2012', ...
            ['Evans, A. C., Janke, A. L., Collins, D. L., &amp; Baillet, S. (2012). Brain templates and atlases. ' ...
            '<em>NeuroImage</em>, <strong>62</strong>, 911&#8211;922. ' ...
            '<a href="https://doi.org/10.1016/j.neuroimage.2012.01.024" target="_blank" rel="noopener">https://doi.org/10.1016/j.neuroimage.2012.01.024</a>']);
    end

    % Thermal
    if f.run_thermal
        refs{end+1} = ref( ...
            'Pennes, 1948', ...
            ['Pennes, H. H. (1948). Analysis of tissue and arterial blood temperatures in the resting human forearm. ' ...
            '<em>J Appl Physiol</em>, <strong>1</strong>, 93&#8211;122. ' ...
            '<a href="https://doi.org/10.1152/jappl.1948.1.2.93" target="_blank" rel="noopener">https://doi.org/10.1152/jappl.1948.1.2.93</a>']);
        refs{end+1} = ref( ...
            'Sapareto &amp; Dewey, 1984', ...
            ['Sapareto, S. A., &amp; Dewey, W. C. (1984). Thermal dose determination in cancer therapy. ' ...
            '<em>Int J Radiat Oncol Biol Phys</em>, <strong>10</strong>, 787&#8211;800. ' ...
            '<a href="https://doi.org/10.1016/0360-3016(84)90379-1" target="_blank" rel="noopener">https://doi.org/10.1016/0360-3016(84)90379-1</a>']);
    end
    if isfield(f, 'use_cem43_iso') && f.use_cem43_iso
        refs{end+1} = ref( ...
            'ISO 14708-3:2017', ...
            ['ISO 14708-3:2017. Implants for surgery &#8212; Active implantable medical devices &#8212; ' ...
            'Part 3: Implantable neurostimulators (Clause 17.1, Formula 1). International Organization for Standardization, Geneva. ' ...
            '<a href="https://www.iso.org/standard/60539.html" target="_blank" rel="noopener">https://www.iso.org/standard/60539.html</a>']);
    end

    % ITRUSST (always cited)
    refs{end+1} = ref( ...
        'Martin et al., 2024', ...
        ['Martin, E., Aubry, J.-F., Schafer, M., Verhagen, L., Treeby, B., &amp; Pauly, K. B. (2024). ITRUSST consensus on standardised reporting for transcranial ultrasound stimulation. ' ...
        '<em>Brain Stimul</em>, <strong>17</strong>, 607&#8211;615. ' ...
        '<a href="https://doi.org/10.1016/j.brs.2024.04.013" target="_blank" rel="noopener">https://doi.org/10.1016/j.brs.2024.04.013</a>']);
    refs{end+1} = ref( ...
        'Aubry et al., 2025', ...
        ['Aubry, J.-F., Attali, D., et al. (2025). ITRUSST consensus on biophysical safety for transcranial ultrasound stimulation. ' ...
        '<em>Brain Stimul</em>, <strong>18</strong>, 1896&#8211;1905. ' ...
        '<a href="https://doi.org/10.1016/j.brs.2025.10.007" target="_blank" rel="noopener">https://doi.org/10.1016/j.brs.2025.10.007</a>']);

    items_html = strjoin(refs, '');
    html = ['<details class="boilerplate-refs" id="methods-refs">' ...
            '<summary class="boilerplate-refs-toggle">References</summary>' ...
            '<ol class="boilerplate-ref-list">' items_html '</ol>' ...
            '</details>'];
end

function [txt, src, prestus_tag] = build_uncertainty_sentence(parameters)
% Methods sentence of an uncertainty variant run (parameters.uncertainty.variant,
% set by UNCERTAINTY_PIPELINE), the bounds' data set (UNCERTAINTY_BOUNDS_SOURCE)
% for the reference list, and PRESTUS's in-text citation, lettered 2026a when
% the data set has the same author and year. Empty txt and src otherwise.
    txt = ''; src = []; prestus_tag = 'Kosciessa et al., 2026';
    if ~isfield(parameters, 'uncertainty') || ~isfield(parameters.uncertainty, 'variant') || ...
            isempty(parameters.uncertainty.variant)
        return
    end
    name = char(parameters.uncertainty.variant);
    variants = uncertainty_variants();
    v = variants(strcmp({variants.name}, name));
    if isempty(v)
        return
    end
    src = uncertainty_bounds_source();
    data_tag = src.dataset_short;
    if strcmp(data_tag, prestus_tag)
        prestus_tag = [prestus_tag 'a'];
        data_tag    = [data_tag 'b'];
    end
    esc = @html_utils.escape;
    source_txt = sprintf('%s (%s; %s)', esc(src.name), esc(data_tag), src.url);
    if strcmp(name, 'default')
        txt = sprintf(['This simulation is the default variant of an uncertainty analysis that repeated ' ...
            'it with four media at the ITRUSST tissue-property bounds (%s), taken from %s.'], ...
            esc(src.paper_short), source_txt);
        return
    end
    switch name
        case 'temp_high',  goal = 'per brain and skull property, the lower or upper bound that maximises brain heating';
        case 'temp_low',   goal = 'per brain and skull property, the lower or upper bound that minimises brain heating';
        case 'trans_high', goal = 'per acoustic property, the lower or upper bound that maximises brain intensity';
        otherwise,         goal = 'per acoustic property, the lower or upper bound that minimises brain intensity';
    end
    txt = sprintf(['This simulation is the %s variant of an uncertainty analysis: its medium took, %s, ' ...
        'following the ITRUSST tissue-property bounds (%s), with values from %s. Attenuation and ' ...
        'absorption bounds at 500&#8201;kHz were converted to coefficients at 1&#8201;MHz assuming a ' ...
        'linear frequency dependence (y&#8201;=&#8201;1), and the skull bound was applied to all skull ' ...
        'compartments.'], esc(v.label), goal, esc(src.paper_short), source_txt);
    if isfield(parameters.uncertainty, 'bounds_edited') && logical(parameters.uncertainty.bounds_edited)
        txt = [txt ' Some bound values were edited for this run (simulation.uncertainty_overrides), so ' ...
            'it no longer brackets the ITRUSST bounds.'];
    end
end

function s = ref(tag, text_html)
% Format a single reference list item.
    s = sprintf('<li>%s</li>', text_html);
end

function [params_abs, spec] = effective_absorption(parameters)
% parameters with the effective absorption_coeff and absorption_fraction of
% each layer (THERMAL_ABSORPTION_PROPERTIES), and a methods sentence naming
% the tissues whose absorption was specified as a coefficient or a fraction
    params_abs = parameters;
    spec = '';
    if ~isfield(parameters, 'medium_properties') || ~isfield(parameters, 'layers')
        return
    end
    by_coeff = {}; by_fraction = {}; mapped = false;
    layer_names = fieldnames(parameters.layers);
    for i = 1:numel(layer_names)
        name = layer_names{i};
        if ~isfield(parameters.medium_properties, name) || ~isstruct(parameters.medium_properties.(name)); continue; end
        a = thermal_absorption_properties(parameters, name);
        params_abs.medium_properties.(name).absorption_coeff    = a.absorption_coeff;
        params_abs.medium_properties.(name).absorption_fraction = a.absorption_fraction;
        label = html_utils.escape(strrep(name, '_', ' '));
        if strcmp(a.model, 'coefficient')
            by_coeff{end+1} = label; %#ok<AGROW>
        else
            by_fraction{end+1} = label; %#ok<AGROW>
        end
        mapped = mapped || a.attenuation_mapped;
    end
    parts = {};
    if ~isempty(by_coeff)
        parts{end+1} = ['as a coefficient for ' strjoin(by_coeff, ', ')];
    end
    if ~isempty(by_fraction)
        parts{end+1} = ['as a fraction of attenuation for ' strjoin(by_fraction, ', ')];
    end
    if ~isempty(parts)
        spec = [' Absorption was specified ' strjoin(parts, ' and ') '.'];
    end
    if mapped
        spec = [spec ' Skull values refer to the configured skull attenuation; ' ...
                'the skull absorption fraction was applied to the pseudo-CT mapped attenuation.'];
    end
end

function s = tissue_props_sentence(parameters, props, lead)
% Inline per-tissue property values for the methods text, e.g.
% " <lead>: brain, c = 1546 m/s, rho = 1046 kg/m3; skin, ...".
% props rows: {field, symbol_html, fmt, unit_html}. Rows whose symbol was
% already emitted for a tissue are skipped (alias fields such as
% specific_heat / specific_heat_capacity). Returns '' when nothing is known.
    s = '';
    if ~isfield(parameters, 'medium_properties') || ~isfield(parameters, 'layers')
        return
    end
    med = parameters.medium_properties;
    layer_names = fieldnames(parameters.layers);
    tissue_strs = {};
    for i = 1:numel(layer_names)
        name = layer_names{i};
        if ~isfield(med, name) || ~isstruct(med.(name)); continue; end
        vals = {}; seen = {};
        for r = 1:size(props, 1)
            [field, sym, fmtstr, unit] = props{r, :};
            if ismember(sym, seen) || ~isfield(med.(name), field); continue; end
            v = med.(name).(field);
            if isnumeric(v) && isscalar(v) && ~isnan(v)
                vals{end+1} = sprintf(['%s&#8201;=&#8201;' fmtstr '%s'], sym, v, unit); %#ok<AGROW>
                seen{end+1} = sym; %#ok<AGROW>
            end
        end
        if ~isempty(vals)
            tissue_strs{end+1} = [html_utils.escape(strrep(name, '_', ' ')) ', ' strjoin(vals, ', ')]; %#ok<AGROW>
        end
    end
    if ~isempty(tissue_strs)
        s = [' ' lead ': ' strjoin(tissue_strs, '; ') '.'];
    end
end

function s = build_exposure_results_sentence(csv_table, is_layered, run_thermal, use_cem43_iso)
% Simulated exposure values for the methods text, read from the same CSV
% columns as the safety dashboard. Values that are unavailable are omitted;
% returns '' when none are available.
    s = '';
    deg = '&#8201;&#176;C';
    function out = join_tissues(prefix, fmtstr, unit)
        % "X (brain), Y (skull), Z (skin)" for the available columns.
        % (tp, not parts: nested-function variables are shared with the parent)
        tp = {};
        for t = {'brain', 'skull', 'skin'}
            v = csv_value(csv_table, [prefix '_' t{1}]);
            if ~isnan(v)
                tp{end+1} = sprintf([fmtstr '%s (%s)'], v, unit, t{1}); %#ok<AGROW>
            end
        end
        out = strjoin(tp, ', ');
    end

    parts = {};
    if is_layered
        isppa_b = csv_value(csv_table, 'Isppa_brain');
        if ~isnan(isppa_b)
            parts{end+1} = sprintf(['the peak <em>in situ</em> I<sub>SPPA</sub> ' ...
                'in the brain was %.3g&#8201;W/cm<sup>2</sup>'], isppa_b);
        end
        ipa_t = csv_value(csv_table, 'Ipa_target');
        if ~isnan(ipa_t)
            parts{end+1} = sprintf('the pulse-average intensity at the nominal target was %.3g&#8201;W/cm<sup>2</sup>', ipa_t);
        end
        mi_tc = csv_value(csv_table, 'MI_tc');
        if ~isnan(mi_tc)
            parts{end+1} = sprintf('MI<sub>tc</sub> was %.2f', mi_tc);
        end
    else
        isppa = csv_value(csv_table, 'Isppa');
        if ~isnan(isppa)
            parts{end+1} = sprintf('the free-field I<sub>SPPA</sub> was %.3g&#8201;W/cm<sup>2</sup>', isppa);
        end
        mi = csv_value(csv_table, 'MI');
        if ~isnan(mi)
            parts{end+1} = sprintf('the free-field MI was %.2f', mi);
        end
        [pv, pu] = scale_pressure(csv_value(csv_table, 'Psptp'));
        if ~isnan(pv)
            parts{end+1} = sprintf('the spatial-peak temporal-peak pressure was %.3g&#8201;%s', pv, pu);
        end
    end
    fd = csv_value(csv_table, 'real_focal_distance_ep_mm');
    if ~isnan(fd)
        parts{end+1} = sprintf(['the intensity peak lay %.1f&#8201;mm from the ' ...
            'transducer exit plane'], fd);
    end

    if run_thermal && is_layered
        rise = join_tissues('riseT', '%.2f', deg);
        if ~isempty(rise); parts{end+1} = ['the peak temperature rise was ' rise]; end
        maxt = join_tissues('maxT', '%.2f', deg);
        if ~isempty(maxt); parts{end+1} = ['the peak absolute temperature was ' maxt]; end
        cem = join_tissues(iff(use_cem43_iso, 'CEM43iso', 'CEM43'), '%.3g', '&#8201;min');
        if ~isempty(cem)
            parts{end+1} = sprintf('the thermal dose (CEM43%s) was %s', ...
                iff(use_cem43_iso, ', ISO form', ''), cem);
        end
    end

    if isempty(parts); return; end
    % Capitalise the first clause and join with semicolons.
    parts{1}(1) = upper(parts{1}(1));
    s = [strjoin(parts, '; ') '.'];
end


function [v, detail] = get_prestus_version(parameters)
% PRESTUS version of the code that ran the simulation: io.prestus_version
% (recorded by path_log_setup), else the current checkout (git describe),
% else the VERSION file. Returns the version string (e.g.
% 'v0.6.1-406-g881e7082') and a detail string with commit, commit date and
% uncommitted changes, or empty strings if not found.
    % parameters.version overrides everything (non-standard installs).
    v = '';
    detail = '';
    info = [];
    if isfield(parameters, 'io') && isfield(parameters.io, 'prestus_version') && ...
            isstruct(parameters.io.prestus_version)
        info = parameters.io.prestus_version;
    else
        [~, ~, info] = prestus_version();   % reports 'unknown' itself without git
    end
    if ~isempty(info) && ~strcmp(info.version, 'unknown')
        v = info.version;
        detail = sprintf('commit %s, %s', info.commit, info.commit_date);
        if strcmp(info.dirty, 'yes'), detail = [detail ', with uncommitted changes']; end
        if ~isfield(parameters, 'io') || ~isfield(parameters.io, 'prestus_version')
            detail = [detail '; read at report time, not recorded by the run'];
        end
    end
    if isfield(parameters, 'version') && ischar(parameters.version) && ~isempty(parameters.version)
        v = parameters.version;
        detail = '';
    end
    if ~isempty(v), return; end
    this_dir = fileparts(mfilename('fullpath'));   % functions/report/
    repo_root = fullfile(this_dir, '..', '..');    % PRESTUS root
    ver_file  = fullfile(repo_root, 'VERSION');
    if isfile(ver_file)
        raw = strtrim(fileread(ver_file));
        if ~isempty(raw)
            v = raw;
        end
    end
end

function v = get_kwave_version(parameters)
% Read k-Wave version from its Contents.m file, resolved via the toolbox path.
% Returns version string (e.g. '1.4') or empty string if not found.
    v = '';
    % Prefer path stored in parameters if set
    kw_root = '';
    if isfield(parameters, 'paths') && isfield(parameters.paths, 'kwave_toolbox')
        kw_root = parameters.paths.kwave_toolbox;
    end
    if isempty(kw_root)
        % Fall back: find kWaveGrid on the MATLAB path
        kw_grid = which('kWaveGrid');
        if ~isempty(kw_grid)
            kw_root = fileparts(kw_grid);
        end
    end
    if ~isempty(kw_root)
        contents = fullfile(kw_root, 'Contents.m');
        if isfile(contents)
            txt = fileread(contents);
            tok = regexp(txt, 'Version\s+([\d.]+)', 'tokens', 'once');
            if ~isempty(tok)
                v = tok{1};
            end
        end
    end
end

function html = build_simulation_summary(csv_table, parameters, is_layered)
% Quick-glance summary cards showing key simulation outcomes.
    html = '<section class="report-section" id="summary">';
    html = [html '<h2>Simulation Summary</h2>'];
    html = [html '<div class="summary-grid">'];

    % Always show: Ipa at the nominal target, then the focal distance and Isppa
    % at the empirical peak (apex- and exit-plane-referenced). These are two
    % different locations — label them so readers don't conflate
    % target-position with peak-position.
    html = [html summary_card('Ipa at target (nominal)', csv_value(csv_table, 'Ipa_target'), 'W/cm²')];
    html = [html summary_card('Focal distance (peak, apex-ref.)', csv_value(csv_table, 'real_focal_distance_bowl_mm'), 'mm')];
    html = [html summary_card('Focal distance (peak, exit-plane-ref.)', csv_value(csv_table, 'real_focal_distance_ep_mm'), 'mm')];
    html = [html summary_card('Isppa at peak', csv_value(csv_table, 'Isppa'), 'W/cm²')];

    if is_layered
        html = [html summary_card('ISPPA brain', csv_value(csv_table, 'Isppa_brain'), 'W/cm²')];
        html = [html summary_card('-6dB vol. brain', csv_value(csv_table, 'halfmax_ISPPA_volume_brain_mm3'), 'mm³')];
    else
        [p_val, p_unit] = scale_pressure(csv_value(csv_table, 'Psptp'));
        html = [html summary_card('Psptp', p_val, p_unit)];
    end

    % Thermal summary if available
    if is_layered && isfield(parameters.modules, 'run_heating_sims') && parameters.modules.run_heating_sims
        html = [html summary_card('Max temp.', csv_value(csv_table, 'maxT'), [char(176) 'C'])];
    end

    html = [html '</div>'];
    html = [html '</section>'];
end

function html = summary_card(label, value, unit)
% Single summary metric card.
    if isnan(value)
        val_str = 'N/A';
    else
        val_str = sprintf('%.4g', value);
    end
    html = '<div class="summary-card">';
    html = [html sprintf('<div class="summary-label">%s</div>', html_utils.escape(label))];
    html = [html sprintf('<div class="summary-value">%s</div>', val_str)];
    html = [html sprintf('<div class="summary-unit">%s</div>', html_utils.escape(unit))];
    html = [html '</div>'];
end

function [val, unit] = scale_pressure(val_Pa)
% Auto-scale pressure value to Pa, kPa, or MPa for display.
    if isnan(val_Pa)
        val  = NaN;
        unit = 'Pa';
    elseif abs(val_Pa) >= 1e6
        val  = val_Pa / 1e6;
        unit = 'MPa';
    elseif abs(val_Pa) >= 1e3
        val  = val_Pa / 1e3;
        unit = 'kPa';
    else
        val  = val_Pa;
        unit = 'Pa';
    end
end

function val = csv_value(csv_table, col_name)
% Extract last-row numeric value from CSV table, or NaN if missing.
    val = NaN;
    if ~isempty(csv_table) && ismember(col_name, csv_table.Properties.VariableNames)
        v = csv_table.(col_name);
        if isnumeric(v) && ~isempty(v)
            val = v(end);
        end
    end
end

function html = build_medium_properties_section(parameters)
    html = '';

    use_bb = isfield(parameters, 'acoustic_backend') && ...
             strcmpi(parameters.acoustic_backend, 'babelbrain');

    if use_bb
        html = build_medium_properties_babelbrain(parameters);
        return
    end

    if ~isfield(parameters, 'medium_properties') || ~isfield(parameters, 'layers')
        html = '<p class="placeholder">Missing medium or layers data.</p>';
        return
    end

    params_abs = effective_absorption(parameters); % both absorption quantities per tissue
    med = params_abs.medium_properties;
    layer_names = fieldnames(parameters.layers);

    valid_tissues = {};
    tissue_labels = {};
    for i = 1:length(layer_names)
        layer_name = layer_names{i};
        if isfield(med, layer_name)
            valid_tissues{end+1} = layer_name;
            switch layer_name
                case 'skull_cortical'
                    tissue_labels{end+1} = 'Skull (cortical)';
                case 'skull_trabecular'
                    tissue_labels{end+1} = 'Skull (trabecular)';
                otherwise
                    tissue_labels{end+1} = strrep(layer_name, '_', ' ');
            end
        end
    end

    if isempty(valid_tissues)
        html = '<p class="placeholder">No matching layers found in medium properties.</p>';
        return
    end

    props = {'sound_speed', 'Sound speed', 'm/s'; ...
             'density', 'Density', 'kg/m³'; ...
             'alpha_coeff', 'Attenuation coeff.', 'dB/(MHz^y·cm)'; ...
             'alpha_power', 'Attenuation power', ''; ...
             'thermal_conductivity', 'Thermal cond.', 'W/(m·K)'; ...
             'specific_heat_capacity', 'Specific heat', 'J/(kg·K)'; ...
             'perfusion', 'Perfusion rate', 'kg/(m³·s)'; ...
             'absorption_coeff', 'Absorption coeff.', 'dB/(MHz^y·cm)'; ...
             'absorption_fraction', 'Absorption fraction', 'Fraction'};

    html = '<div class="table-wrapper"><table class="data-table">';
    html = [html '<thead><tr><th>Property</th><th>Unit</th>'];
    for t = 1:length(valid_tissues)
        html = [html sprintf('<th>%s</th>', html_utils.escape(tissue_labels{t}))];
    end
    html = [html '</tr></thead><tbody>'];

    for p = 1:size(props, 1)
        field = props{p, 1}; label = props{p, 2}; unit = props{p, 3};
        html = [html sprintf('<tr><td><strong>%s</strong></td><td>%s</td>', ...
            html_utils.escape(label), html_utils.escape(unit))];
        for t = 1:length(valid_tissues)
            tissue = valid_tissues{t};
            if isfield(med.(tissue), field) && isnumeric(med.(tissue).(field)) && isscalar(med.(tissue).(field))
                html = [html sprintf('<td>%.4g</td>', med.(tissue).(field))];
            else
                html = [html '<td>&mdash;</td>'];
            end
        end
        html = [html '</tr>'];
    end
    html = [html '</tbody></table></div>'];

    html = [html sprintf('<p class="note"><strong>Active layers:</strong> %s</p>', ...
        strjoin(tissue_labels, ', '))];
end

function html = build_medium_properties_babelbrain(parameters)
% Build the Medium Properties section for BabelBrain runs.
% Reads the Material matrix from the DataForSim.h5 output and converts
% units for display. BabelBrain Material rows: Water(0), Skin(1),
% Cortical(2), Trabecular(3), Brain(4), [WhiteMatter(5), GrayMatter(6), CSF(7)].
% Columns: [Density(kg/m³), LongSoS(m/s), ShearSoS(m/s), LongAtt(Np/m), ShearAtt(Np/m)].
    html = '';

    % Locate DataForSim.h5 — same naming logic as babelbrain_wrapper
    h5_path = '';
    try
        out_dir  = parameters.io.dir_cache;
        subj_id  = sprintf('sub-%03d', parameters.subject_id);
        target   = strrep(parameters.io.output_affix, '_', '');
        if isempty(target), target = 'target'; end
        bb       = safe_field(parameters, 'babelbrain', struct());
        freq_hz  = parameters.transducer(1).freq_hz;
        freq_kHz = round(freq_hz / 1e3);
        ppw      = safe_field(bb, 'ppw', 6);
        h5_name  = sprintf('%s_%dkHz_%dPPW_DataForSim.h5', target, freq_kHz, ppw);
        h5_path  = fullfile(out_dir, subj_id, h5_name);
        if ~isfile(h5_path)
            candidates = dir(fullfile(out_dir, subj_id, '*DataForSim.h5'));
            if ~isempty(candidates)
                h5_path = fullfile(candidates(end).folder, candidates(end).name);
            else
                h5_path = '';
            end
        end
    catch ME
        % The report is still written without this input; the reason is shown.
        warn('PRESTUS:report:inputUnreadable', 'Report: %s not read: %s', 'BabelBrain input file lookup', ME.message);
        h5_path = '';
    end

    mat = [];
    if ~isempty(h5_path) && isfile(h5_path)
        try
            ensure_hdf5_plugin_path('', 'babelbrain');
            mat_raw = h5read(h5_path, '/Material');
            % h5read returns [5 x N] (column-major); transpose to [N x 5]
            if size(mat_raw, 1) == 5 && size(mat_raw, 2) > 1
                mat_raw = mat_raw';
            end
            mat = double(mat_raw);
        catch ME
            % The report is still written without this input; the reason is shown.
            warn('PRESTUS:report:inputUnreadable', 'Report: %s not read: %s', 'BabelBrain material table', ME.message);
        end
    end

    if isempty(mat)
        html = ['<p class="placeholder">BabelBrain material properties not available ' ...
                '(DataForSim.h5 not found or /Material dataset missing).</p>'];
        return
    end

    % BabelBrain material row labels (fixed ordering from babel_integration_base.py)
    bb_row_labels  = {'Water', 'Skin', 'Skull (cortical)', 'Skull (trabecular)', 'Brain', ...
                      'White matter', 'Gray matter', 'CSF'};
    n_rows = min(size(mat, 1), numel(bb_row_labels));

    % Frequency for attenuation unit conversion (Np/m → dB/cm/MHz)
    freq_mhz = NaN;
    if isfield(parameters, 'transducer') && ~isempty(parameters.transducer) && ...
            isfield(parameters.transducer, 'freq_hz') && isnumeric(parameters.transducer(1).freq_hz)
        freq_mhz = parameters.transducer(1).freq_hz / 1e6;
    end

    % CT-derived skull note
    use_ct = isfield(parameters, 'babelbrain') && ...
             isfield(parameters.babelbrain, 'ct_mapping') && ...
             ~isempty(parameters.babelbrain.ct_mapping);
    skull_note = '';
    if use_ct
        skull_note = ' Skull properties are CT-derived (voxel-by-voxel); values shown are the simulation-wide mean.';
    end

    html = '<div class="table-wrapper"><table class="data-table">';
    html = [html '<thead><tr>' ...
        '<th>Tissue</th>' ...
        '<th>Density<br><small>kg/m³</small></th>' ...
        '<th>Long. SoS<br><small>m/s</small></th>' ...
        '<th>Shear SoS<br><small>m/s</small></th>' ...
        '<th>Long. att.<br><small>Np/m</small></th>' ...
        '<th>Long. att.<br><small>dB/cm</small></th>'];
    if ~isnan(freq_mhz)
        html = [html sprintf('<th>Long. att.<br><small>dB/cm/MHz @ %.3g MHz</small></th>', freq_mhz)];
    end
    html = [html '<th>Shear att.<br><small>Np/m</small></th></tr></thead><tbody>'];

    NP_TO_DB_PER_CM = 20 / log(10) / 100;  % Np/m → dB/cm

    for r = 1:n_rows
        row = mat(r, :);
        den   = row(1);  lsos  = row(2);  ssos  = row(3);
        latt  = row(4);  satt  = row(5);
        latt_db = latt * NP_TO_DB_PER_CM;
        html = [html sprintf('<tr><td><strong>%s</strong></td>', ...
            html_utils.escape(bb_row_labels{r}))];
        html = [html sprintf('<td>%.4g</td><td>%.4g</td><td>%.4g</td><td>%.4g</td><td>%.4g</td>', ...
            den, lsos, ssos, latt, latt_db)];
        if ~isnan(freq_mhz) && freq_mhz > 0
            html = [html sprintf('<td>%.4g</td>', latt_db / freq_mhz)];
        end
        html = [html sprintf('<td>%.4g</td></tr>', satt)];
    end
    html = [html '</tbody></table></div>'];

    html = [html sprintf(['<p class="note">Properties as used by BabelBrain (frequency-dependent; ' ...
        'evaluated at %.3g MHz). Longitudinal attenuation in both Np/m and dB/cm for reference.%s</p>'], ...
        freq_mhz, skull_note)];
end

function html = build_config_summary(parameters, csv_table)
    if nargin < 2; csv_table = []; end
    html = '<table class="config-table">';

    % Simulation type
    html = config_row(html, 'Simulation medium', safe_field(parameters.simulation, 'medium', 'N/A'));
    html = config_row(html, 'Dimensions', sprintf('%dD', safe_field(parameters.grid, 'n_dims', 3)));

    % Grid
    grid_step = safe_field(parameters.grid, 'resolution_mm', NaN);
    if isnumeric(grid_step) && isscalar(grid_step) && ~isnan(grid_step)
        html = config_row(html, 'Grid step', sprintf('%.2f mm', grid_step));
    end
    grid_dims = safe_field(parameters.grid, 'default_dims', []);
    if ~isempty(grid_dims)
        html = config_row(html, 'Grid dims', sprintf('[%s]', strtrim(sprintf('%g ', grid_dims))));
    end
    pml = safe_field(parameters.grid, 'pml_size_effective', ...
              safe_field(parameters.grid, 'pml_size', NaN));
    if isnumeric(pml) && ~any(isnan(pml))
        html = config_row(html, 'PML size', sprintf('[%s]', strtrim(num2str(pml))));
    elseif ischar(pml) || isstring(pml)
        html = config_row(html, 'PML size', char(pml));
    end

    % Transducer (first transducer)
    if isfield(parameters, 'transducer') && ~isempty(parameters.transducer)
        td = parameters.transducer(1);
        td_name_cfg = safe_field(td, 'name', '');
        if ischar(td_name_cfg) && ~isempty(td_name_cfg)
            html = config_row(html, 'Transducer name', td_name_cfg);
        end
        html = config_row(html, 'Frequency', sprintf('%.0f Hz', safe_field(td, 'freq_hz', NaN)));
        if isfield(td, 'type') && isfield(td, td.type)
            html = config_row(html, 'Elements', sprintf('%d', safe_field(td.(td.type), 'elem_n', NaN)));
            html = config_row(html, 'Curvature radius', sprintf('%.0f mm', safe_field(td.(td.type), 'curv_radius_mm', NaN)));
            html = config_row(html, 'Source amplitude', sprintf('%.1f Pa', safe_field(td.(td.type), 'elem_p_amp', NaN)));
        end
        focal = safe_field(td, 'focal_distance_bowl', NaN);
        if isnumeric(focal) && isscalar(focal) && ~isnan(focal)
            html = config_row(html, 'Expected focal distance', sprintf('%.1f mm', focal));
        end
        html = [html build_calibration_provenance_rows(td, csv_table)]; %#ok<AGROW>
        [isppa_msg, isppa_mismatch] = isppa_intent(parameters, 1);
        if ~isempty(isppa_msg)
            if isppa_mismatch
                isppa_msg = ['<span class="badge badge-amber">check</span> ' html_utils.escape(isppa_msg)];
            else
                isppa_msg = html_utils.escape(isppa_msg);
            end
            html = [html sprintf('<tr><th>Modelled intensity</th><td>%s</td></tr>', isppa_msg)]; %#ok<AGROW>
        end
    end

    % Modules
    modules = {'run_source_setup', 'Source setup'; ...
               'run_acoustic_sims', 'Acoustic sims'; ...
               'run_heating_sims', 'Thermal sims'; ...
               'run_posthoc_water_sims', 'Post-hoc water'};
    for i = 1:size(modules, 1)
        val = safe_field(parameters.modules, modules{i,1}, 0);
        if any(val)
            status = 'Enabled';
        else
            status = 'Disabled';
        end
        html = config_row(html, modules{i,2}, status);
    end

    % Thermal protocol (if enabled)
    if isfield(parameters, 'thermal') && isfield(parameters, 'modules') && any(safe_field(parameters.modules, 'run_heating_sims', 0))
        th = parameters.thermal;
        thermal_fields = {'pd', 'Pulse duration'; 'pri', 'Pulse repetition interval'; ...
                          'ptd', 'Pulse train duration'; 'ptri', 'Pulse train rep. interval'; ...
                          'ptrd', 'Pulse train rep. duration'; 'post_ptri_dur', 'Steady-state duration'};
        for i = 1:size(thermal_fields, 1)
            val = safe_field(th, thermal_fields{i,1}, NaN);
            if isnumeric(val) && isscalar(val) && ~isnan(val)
                html = config_row(html, thermal_fields{i,2}, sprintf('%.3f s', val));
            end
        end
    end

    html = [html '</table>'];
end

function html = build_calibration_provenance_rows(td, csv_table)
% Rows documenting where the driven phases/amplitude came from, and whether
% the amplitude was ever calibrated to a free-water k-Wave simulation
% (KWAVE_CALIBRATE_DRIVE) rather than being purely analytical
% (LOAD_TRANSDUCER_FROM_LIBRARY / load_transducer_from_library:uncalibratedAmplitude),
% then the free-water ISPPA of the run with its source (FREEFIELD_LEVELS), for
% every transducer, library-based or not.
    html = '';
    if isfield(td, 'tx_calibration') && isstruct(td.tx_calibration)
        html = library_calibration_rows(td.tx_calibration);
    end
    html = [html freefield_rows(csv_table)];
end

function html = library_calibration_rows(tx_calibration)
    html = '';
    cal = tx_calibration_fields(tx_calibration);

    if isfield(cal, 'library_key') && ~isempty(cal.library_key)
        html = config_row(html, 'Calibration library entry', char(cal.library_key));
    end

    if isfield(cal, 'amp_kwave_calibrated')
        if cal.amp_kwave_calibrated
            detail = '';
            if isfield(cal, 'amp_kwave_r2') && isfinite(cal.amp_kwave_r2)
                detail = sprintf(' (R&sup2;=%.3f, focal error %.2f mm)', ...
                    cal.amp_kwave_r2, safe_field(cal, 'amp_kwave_focal_err_mm', NaN));
            end
            badge = sprintf('<span class="badge badge-green">k-Wave-calibrated</span>%s', detail);
        else
            if isfield(cal, 'amp_kwave_nearest_depth_mm') && isfinite(cal.amp_kwave_nearest_depth_mm)
                detail = sprintf(' &mdash; nearest k-Wave drive calibration at %.1f mm (R&sup2;=%.3f, focal error %.2f mm) ' , ...
                    cal.amp_kwave_nearest_depth_mm, safe_field(cal, 'amp_kwave_r2', NaN), ...
                    safe_field(cal, 'amp_kwave_focal_err_mm', NaN));
            else
                detail = ' &mdash; no depth in this entry has a k-Wave-calibrated drive';
            end
            badge = sprintf('<span class="badge badge-amber">Analytical only</span>%s', detail);
        end
        html = [html sprintf('<tr><th>Amplitude calibration</th><td>%s</td></tr>', badge)]; %#ok<AGROW>
    end
end

function html = freefield_rows(csv_table)
% Free-water ISPPA of the results, its source, the level at the simulated
% drive when results were rescaled, and the analytical prediction with the
% ratio of the reference to it (a check of the source model).
    html = '';
    isppa_wcm2 = csv_value(csv_table, 'freefield_isppa_wcm2');
    drive_wcm2 = csv_value(csv_table, 'freefield_isppa_drive_wcm2');
    pred_wcm2  = csv_value(csv_table, 'freefield_isppa_predicted_wcm2');
    source     = csv_text(csv_table, 'freefield_source');
    predicted_only = startsWith(source, 'rayleigh');
    if isfinite(isppa_wcm2)
        html = [html sprintf('<tr><th>Free-water I<sub>sppa</sub> of the results</th><td>%.2f W/cm&sup2; %s</td></tr>', ...
            isppa_wcm2, freefield_source_badge(source))];
        if isfinite(drive_wcm2) && abs(drive_wcm2 - isppa_wcm2) > 0.01 * isppa_wcm2
            html = [html sprintf(['<tr><th>Free-water I<sub>sppa</sub> at the simulated drive</th>' ...
                '<td>%.2f W/cm&sup2; (results rescaled to the target)</td></tr>'], drive_wcm2)];
        end
    elseif strcmp(source, 'none')   % recorded as unavailable (older CSVs have no source column)
        html = [html ['<tr><th>Free-water I<sub>sppa</sub> of the results</th><td>' ...
            '<span class="badge badge-gray">Not available</span> no free-water simulation, ' ...
            'library value, or analytical prediction for this transducer</td></tr>']];
    end
    if isfinite(pred_wcm2) && ~predicted_only
        detail = '';
        if isfinite(drive_wcm2) && pred_wcm2 > 0
            detail = sprintf(' (reference / predicted at the simulated drive = %.2f)', drive_wcm2 / pred_wcm2);
        end
        html = [html sprintf(['<tr><th>Predicted free-water I<sub>sppa</sub> (Rayleigh)</th>' ...
            '<td>%.2f W/cm&sup2;%s</td></tr>'], pred_wcm2, detail)];
    end
end

function badge = freefield_source_badge(source)
% Badge naming where the free-water ISPPA comes from (FREEFIELD_LEVELS)
    switch source
        case 'kwave_simulation';     badge = '<span class="badge badge-green">Simulated (k-Wave)</span>';
        case 'jwave_water_sim';      badge = '<span class="badge badge-green">Simulated (jwave)</span>';
        case 'babelbrain_water_sim'; badge = '<span class="badge badge-green">Simulated (BabelBrain)</span>';
        case 'library_kwave';        badge = '<span class="badge badge-green">Library, k-Wave-calibrated</span>';
        case 'library_analytical';   badge = '<span class="badge badge-amber">Library, analytical only</span>';
        case 'library';              badge = '<span class="badge badge-amber">Library</span>';
        case 'acoustic_input';       badge = '<span class="badge badge-blue">From the reused pressure map</span>';
        case {'rayleigh_annular', 'rayleigh_matrix'}
            badge = '<span class="badge badge-amber">Predicted (Rayleigh), not simulated</span>';
        case ''
            badge = '';
        otherwise
            badge = sprintf('<span class="badge badge-gray">%s</span>', html_utils.escape(source));
    end
end

function txt = csv_text(csv_table, col_name)
% Last-row text value from the CSV table, or '' if missing.
    txt = '';
    if ~isempty(csv_table) && ismember(col_name, csv_table.Properties.VariableNames)
        v = csv_table.(col_name);
        if iscell(v) && ~isempty(v) && (ischar(v{end}) || isstring(v{end}))
            txt = char(v{end});
        elseif isstring(v) && ~isempty(v) && ~ismissing(v(end))
            txt = char(v(end));
        end
    end
end

function html = build_positioning_section(parameters, subject_id, affix)
    html = '';

    n_trans = 1;
    if isfield(parameters, 'transducer')
        n_trans = numel(parameters.transducer);
    end
    % Sync: all transducers share one positioning image — no trans-XX suffix.
    n_pos_imgs = n_trans;
    if n_trans > 1 && ~is_async_mode(parameters)
        n_pos_imgs = 1;
    end

    found_any = false;
    html = [html '<div class="image-grid image-grid--wide">'];
    for t = 1:n_pos_imgs
        tnn_suffix = trans_suffix(t, n_pos_imgs);
        if n_pos_imgs > 1; cap = sprintf('Transducer %d positioning', t); else; cap = 'Transducer positioning'; end
        img_path = fullfile(parameters.io.dir_img, ...
            sprintf('sub-%03d_positioning%s%s.png', subject_id, affix, tnn_suffix));
        img_html = html_utils.embed_image(img_path, sprintf('Positioning%s', tnn_suffix), cap);
        if ~isempty(img_html)
            html = [html img_html];
            found_any = true;
        end
    end
    html = [html '</div>'];

    if ~found_any
        html = '<p class="placeholder">No positioning images found.</p>';
    end
end

function html = build_acoustic_section(csv_table, parameters, subject_id, medium, affix, is_layered)
    html = '';

    % CSV table with color coding
    if ~isempty(csv_table)
        if is_layered
            limits = get_risk_limits(is_layered, csv_table, report_temp_0(parameters));
            acoustic_cols = get_acoustic_columns();
            html = [html table2html(csv_table, limits, acoustic_cols)];
            html = [html build_aircav_box(csv_table)];

            % For async joint runs show per-transducer Ipa at each transducer's focus
            % extracted from the joint combined intensity map.
            if contains(affix, 'asyncJoint') && ...
                    ismember('Ipa_target_per_trans_wcm2', csv_table.Properties.VariableNames)
                raw = csv_table.Ipa_target_per_trans_wcm2{1};   % bracketed string "[v1,v2,...]"
                vals = str2num(raw(2:end-1)); %#ok<ST2NM>       % strip brackets
                n_tr = numel(vals);
                tbl_html = '<table class="data-table"><thead><tr><th>Transducer</th><th>Ipa at focus (joint map) [W/cm²]</th></tr></thead><tbody>';
                for ti_r = 1:n_tr
                    tbl_html = [tbl_html sprintf('<tr><td>%d</td><td>%.4f</td></tr>', ti_r, vals(ti_r))]; %#ok<AGROW>
                end
                tbl_html = [tbl_html '</tbody></table>'];
                html = [html '<p class="note">Per-transducer I<sub>sppa</sub> at each transducer&apos;s focus, sampled from the joint combined intensity map:</p>'];
                html = [html tbl_html];
            end
        else
            % Water: filter to water-relevant columns only, no safety color coding
            water_cols = get_acoustic_columns_water();
            avail_cols = intersect(water_cols, csv_table.Properties.VariableNames, 'stable');
            if ~isempty(avail_cols)
                sub_table = csv_table(:, avail_cols);
                % Scale pressure values dynamically (Pa -> kPa/MPa based on magnitude)
                if ismember('Psptp', sub_table.Properties.VariableNames)
                    pressure_vals = sub_table{:, 'Psptp'};
                    if ~all(isnan(pressure_vals))
                        [scaled_vals, display_unit] = scale_pressure(pressure_vals);
                        sub_table{:, 'Psptp'} = scaled_vals;
                        % Rename column header to reflect actual unit
                        sub_table.Properties.VariableNames{'Psptp'} = ['Psptp_' display_unit];
                    end
                end
                html = [html table2html(sub_table, struct(), {})];
            else
                html = [html '<p class="placeholder">No acoustic columns found in CSV.</p>'];
            end
        end
    else
        html = [html '<p class="placeholder">No acoustic CSV data found.</p>'];
    end

    % ITRUSST focal-zone metrics (−3 dB / −6 dB region size + FLHM "manufacturer"
    % focal distance) — distinct from both the nominal-target and peak-location
    % values shown above; not part of get_acoustic_columns()/get_acoustic_columns_water()
    % so it needs its own clearly-labelled table.
    html = [html build_focal_zone_table(csv_table)];

    % Intensity images
    n_trans = 1;
    if isfield(parameters, 'transducer')
        n_trans = numel(parameters.transducer);
    end
    % Sync: single combined intensity image — no trans-XX suffix.
    n_int_imgs = n_trans;
    if n_trans > 1 && ~is_async_mode(parameters)
        n_int_imgs = 1;
    end

    has_acoustic_fov = isfield(parameters, 'grid') && ...
        isfield(parameters.grid, 'acoustic_fov_diameter_mm') && ...
        ~isempty(parameters.grid.acoustic_fov_diameter_mm) && ...
        isfield(parameters.grid, 'acoustic_fov_length_mm') && ...
        ~isempty(parameters.grid.acoustic_fov_length_mm);
    if has_acoustic_fov
        t1w_caption = ['Whole-head intensity overlay; dotted white: simulation grid, ' ...
            'dashed red: acoustic FOV'];
    else
        t1w_caption = 'Whole-head intensity overlay; dotted white: simulation grid';
    end

    html = [html '<div class="image-grid">'];
    for t = 1:n_int_imgs
        t_suffix = trans_suffix(t, n_int_imgs);

        % Intensity on segmentation: acoustic_analysis writes per-slice
        % _x/_y/_z files for 3D grids and a single no-dim file for 2D. Probe
        % both.
        html = [html html_utils.embed_image_dims(parameters.io.dir_img, ...
            sprintf('sub-%03d_%s_intensity', subject_id, medium), ...
            sprintf('%s%s', t_suffix, affix), ...
            sprintf('Intensity on segmentation%s', t_suffix), ...
            sprintf('Intensity overlay (segmentation)%s', t_suffix))];

        % Intensity on T1w (grid box dotted; partial-FOV runs draw the FOV box dashed)
        img_path = fullfile(parameters.io.dir_img, ...
            sprintf('sub-%03d_%s_intensity_t1w%s%s.png', subject_id, medium, t_suffix, affix));
        img_html = html_utils.embed_image(img_path, sprintf('Intensity on T1w%s', t_suffix), ...
            sprintf('%s%s', t1w_caption, t_suffix));
        if ~isempty(img_html)
            html = [html img_html];
        end
    end
    html = [html '</div>'];
end

function html = build_aircav_box(csv_table)
% Air-cavity beam-path check (headmodel.air_cavities; ACOUSTIC_ANALYSIS); '' when not run
    html = '';
    flag = csv_value(csv_table, 'aircav_flag');
    if isnan(flag)
        return
    end
    n_vox = csv_value(csv_table, 'aircav_n_vox');
    if csv_value(csv_table, 'aircav_modelled') == 1
        html = sprintf(['<div class="aircav"><strong>Internal air modelled as pressure release</strong> ' ...
            '(experimental): the pressure in %d air voxels was held at zero, so the field includes their ' ...
            'reflection. The air-cavity warning does not apply.</div>'], n_vox);
        return
    end
    if n_vox == 0
        html = ['<div class="aircav"><strong>Air cavities:</strong> none on the simulation grid, ' ...
            'so the beam-path check found nothing to test.</div>'];
        return
    end
    rel_db = csv_value(csv_table, 'aircav_rel_db');
    fmax   = csv_value(csv_table, 'aircav_beam_frac_max');
    depth  = csv_value(csv_table, 'aircav_beam_frac_depth_mm');
    fvol   = csv_value(csv_table, 'aircav_beam_frac_vol');
    numbers = sprintf(['Peak pressure inside the cavities: %.1f dB relative to the brain peak. ' ...
        'Largest share of the &minus;6 dB beam cross-section inside them: %.0f%%'], rel_db, 100 * fmax);
    if isfinite(depth)
        numbers = [numbers sprintf(' (%.1f mm from the exit plane)', depth)];
    end
    numbers = [numbers sprintf('; share of the prefocal &minus;6 dB beam volume: %.0f%%.', 100 * fvol)];
    if flag
        html = ['<div class="aircav flagged"><strong>The beam enters internal air cavities.</strong> ' ...
            numbers ' The simulation fills the cavities as tissue or water. Real air reflects nearly all ' ...
            'of the energy that reaches it, so the field beyond the cavities is overestimated. ' ...
            'Consider another placement.</div>'];
    else
        html = ['<div class="aircav"><strong>Air cavities:</strong> below the warning thresholds. ' numbers '</div>'];
    end
end

function html = build_focal_zone_table(csv_table)
% ITRUSST −3 dB / −6 dB focal-zone metrics, kept visually separate from the
% nominal-target and peak-location numbers above so the three concepts
% (target, peak, focal-zone extent) are never conflated in the report.
    rows = {
        'Peak location, apex-referenced',  'real_focal_distance_bowl_mm',       'mm';
        'Peak location, exit-plane-ref.',  'real_focal_distance_ep_mm',    'mm';
        'FLHM centre (manufacturer-style focal distance), apex-ref.', 'focal_flhm_center_bowl_mm', 'mm';
        'FLHM centre (manufacturer-style focal distance), exit-plane-ref.', 'focal_flhm_center_ep_mm', 'mm';
        '−3 dB focal zone volume',         'focal_vol_3dB_mm3',            'mm³';
        '−6 dB focal zone volume',         'focal_vol_6dB_mm3',            'mm³';
        '−3 dB centroid, apex-referenced', 'focal_centroid_3dB_bowl_mm',   'mm';
        '−3 dB centroid, exit-plane-ref.', 'focal_centroid_3dB_ep_mm',     'mm';
        '−3 dB focal width, axial (FWHM)', 'focal_fwhm_axial_mm',          'mm';
        '−3 dB focal width, lateral, narrowest (FWHM)', 'focal_fwhm_lateral_min_mm', 'mm';
        '−3 dB focal width, lateral, widest (FWHM)',    'focal_fwhm_lateral_max_mm', 'mm';
        '−6 dB focal width, axial',        'focal_6dB_axial_mm',           'mm';
        '−6 dB focal width, lateral, narrowest', 'focal_6dB_lateral_min_mm', 'mm';
        '−6 dB focal width, lateral, widest',    'focal_6dB_lateral_max_mm', 'mm';
    };

    avail = false(size(rows, 1), 1);
    if ~isempty(csv_table)
        for r = 1:size(rows, 1)
            avail(r) = ismember(rows{r, 2}, csv_table.Properties.VariableNames) && ...
                       ~isnan(csv_value(csv_table, rows{r, 2}));
        end
    end

    if ~any(avail)
        html = '';
        return
    end

    html = '<h3>ITRUSST focal-zone metrics</h3>';
    html = [html '<p class="note">Region-level metrics (Martin et al. 2025 ITRUSST reporting), ' ...
            'distinct from the single-point &quot;Ipa at target (nominal)&quot; and ' ...
            '&quot;Focal distance (peak, apex-ref.)&quot; values above.</p>'];
    html = [html '<div class="table-wrapper"><table class="data-table"><thead><tr>' ...
            '<th>Metric</th><th>Value</th><th>Unit</th></tr></thead><tbody>'];
    for r = find(avail)'
        val = csv_value(csv_table, rows{r, 2});
        html = [html sprintf('<tr><td>%s</td><td>%.4g</td><td>%s</td></tr>', ...
                html_utils.escape(rows{r, 1}), val, html_utils.escape(rows{r, 3}))]; %#ok<AGROW>
    end
    html = [html '</tbody></table></div>'];
end

function html = build_thermal_section(csv_table, parameters, subject_id, medium, affix, is_layered)
    html = '';

    % CSV thermal columns with color coding
    if ~isempty(csv_table)
        if is_layered
            limits = get_risk_limits(is_layered, csv_table, report_temp_0(parameters));
            thermal_cols = get_thermal_columns();
        else
            thermal_cols = get_thermal_columns_water();
        end
        avail_cols = intersect(thermal_cols, csv_table.Properties.VariableNames, 'stable');
        if ~isempty(avail_cols)
            sub_table = csv_table(:, avail_cols);
            if is_layered
                html = [html table2html(sub_table, limits, avail_cols)];
            else
                html = [html table2html(sub_table, limits, fieldnames(limits)')];
            end
        else
            html = [html '<p class="placeholder">No thermal columns found in CSV.</p>'];
        end
    end

    % Thermal images — {filename_pattern, label}
    % Patterns use new naming: sub-NNN_medium-MEDIUM{affix}_{metric}.png
    td = parameters.io.dir_img;
    thermal_images = {
        fullfile(td, sprintf('sub-%03d_%s_thermal%s.png',         subject_id, medium, affix)), 'Temperature vs time (focal)';
        fullfile(td, sprintf('sub-%03d_%s_thermalrise%s.png',     subject_id, medium, affix)), 'Temperature rise vs time (focal)';
        fullfile(td, sprintf('sub-%03d_%s_CEM%s.png',             subject_id, medium, affix)), 'CEM43 (kWave) vs time (focal)';
        fullfile(td, sprintf('sub-%03d_%s_CEM_iso%s.png',         subject_id, medium, affix)), 'CEM43 (ISO) vs time (focal)';
        fullfile(td, sprintf('sub-%03d_%s_thermal_max%s.png',     subject_id, medium, affix)), 'Temperature vs time (layer max)';
        fullfile(td, sprintf('sub-%03d_%s_thermalrise_max%s.png', subject_id, medium, affix)), 'Temperature rise vs time (layer max)';
        fullfile(td, sprintf('sub-%03d_%s_CEM_max%s.png',         subject_id, medium, affix)), 'CEM43 (kWave) vs time (layer max)';
        fullfile(td, sprintf('sub-%03d_%s_CEM_iso_max%s.png',     subject_id, medium, affix)), 'CEM43 (ISO) vs time (layer max)';
        fullfile(td, sprintf('sub-%03d_%s_thermal_protocol%s.png',subject_id, medium, affix)), 'Thermal protocol diagram';
    };

    html = [html '<div class="image-grid">'];
    % Max-temperature anatomical overlay: thermal_analysis writes per-slice
    % _x/_y/_z files for 3D grids and a single no-dim file for 2D. Probe both.
    html = [html html_utils.embed_image_dims(td, ...
        sprintf('sub-%03d_%s_maxT', subject_id, medium), affix, ...
        'Max temperature overlay', 'Max temperature overlay')];
    for i = 1:size(thermal_images, 1)
        img_path = thermal_images{i,1};
        img_html = html_utils.embed_image(img_path, thermal_images{i,2}, thermal_images{i,2});
        if ~isempty(img_html)
            html = [html img_html];
        end
    end
    html = [html '</div>'];

    % Note about heating animation
    avi_path = fullfile(parameters.io.dir_img, ...
        sprintf('sub-%03d_%s_heating_animation%s.avi', subject_id, medium, affix));
    if isfile(avi_path)
        html = [html sprintf('<p class="note">Heating animation available: <code>%s</code></p>', ...
            html_utils.escape(avi_path))];
    end

end

function tf = has_diagnostics(parameters, is_layered)
% Diagnostics section: with debug outputs or a segmentation report
    seg = is_layered;
    if isfield(parameters, 'report') && isfield(parameters.report, 'segmentation') && ~isempty(parameters.report.segmentation)
        seg = seg && isequal(double(parameters.report.segmentation), 1);
    end
    tf = seg || debug_on(parameters);
end

function html = build_debug_section(parameters, subject_id, medium, affix)
% Links to the stand-alone segmentation and debug reports, which hold the
% head-model postprocessing steps and every debug output of the run
    report_dir = parameters.io.dir_reports;
    items = {
        sprintf('sub-%03d_%s_segmentation_report%s.html', subject_id, medium, affix), ...
            'Segmentation report', ...
            'how the SimNIBS segmentation became the simulation medium, step by step (report.segmentation)'
        sprintf('sub-%03d_%s_debug_report%s.html', subject_id, medium, affix), ...
            'Debug report', ...
            'all debug figures and volumes of this run, by stage (simulation.debug, report.debug)'
        };
    % the debug report is written after this one, at the end of the run
    debug_expected = debug_on(parameters) && ~(isfield(parameters, 'report') && ...
        isfield(parameters.report, 'debug') && isequal(double(parameters.report.debug), 0));
    expected = [false, debug_expected];
    rows = {};
    for i = 1:size(items, 1)
        f = fullfile(report_dir, items{i, 1});
        if isfile(f) || expected(i)
            rows{end+1} = sprintf('<tr><td><a href="%s">%s</a></td><td>%s</td></tr>', ...
                html_utils.escape(report_link(f, report_dir)), items{i, 2}, html_utils.escape(items{i, 3})); %#ok<AGROW>
        end
    end
    if isempty(rows)
        html = ['<p class="placeholder">No segmentation or debug report found next to this report ' ...
            '(the debug report is written at the end of the run).</p>'];
        return
    end
    html = ['<table class="data-table"><tbody>' strjoin(rows, '') '</tbody></table>'];
end

function html = build_posthoc_section(parameters)
    if isfield(parameters.modules, 'run_posthoc_water_sims') && parameters.modules.run_posthoc_water_sims
        html = '<span class="badge badge-green">Requested</span>';
    else
        html = '<span class="badge badge-gray">Not requested</span>';
    end
end

function html = build_performance_section(parameters, subject_id, medium, affix)
    html = '';

    log_path = find_log_file(parameters, subject_id, medium, affix);
    if isempty(log_path)
        html = '<p class="placeholder">No log file found.</p>';
        return
    end

    timer_data = parse_timer_lines(log_path);
    if isempty(timer_data)
        html = '<p class="placeholder">No timer data found in log.</p>';
        return
    end

    html = [html '<div class="table-wrapper"><table class="data-table">'];
    html = [html '<thead><tr><th>Stage</th><th>Duration (s)</th><th>Peak RAM (GB)</th>' ...
            '<th>&Delta;RAM (GB)</th><th>&Delta;HDD (GB)</th></tr></thead>'];
    html = [html '<tbody>'];
    for i = 1:length(timer_data)
        d = timer_data(i);
        html = [html sprintf('<tr><td>%s</td><td>%.2f</td><td>%.2f</td><td>%.2f</td><td>%.2f</td></tr>', ...
            html_utils.escape(d.label), d.duration_s, d.peak_ram_gb, d.delta_ram_gb, d.delta_hdd_gb)];
    end
    html = [html '</tbody></table></div>'];
end

function html = build_log_section(parameters, subject_id, medium, affix)
    html = '';

    log_path = find_log_file(parameters, subject_id, medium, affix);
    if isempty(log_path)
        html = '<p class="placeholder">No log file found.</p>';
        return
    end

    % Read all lines in the log (beginning crucial for parameters)
    fid = fopen(log_path, 'r');
    if fid == -1
        html = '<p class="placeholder">Cannot read log file.</p>';
        return
    end
    lines = {};
    line = fgetl(fid);
    while ischar(line)
        lines{end+1} = line; %#ok<AGROW>
        line = fgetl(fid);
    end
    fclose(fid);

    n = length(lines);
    tail_lines = lines(end-n+1:end);
    log_text = strjoin(tail_lines, newline);

    html = [html sprintf('<p class="note">Log: <code>%s</code></p>', ...
        html_utils.escape(log_path))];
    html = [html '<pre class="log-block">' html_utils.escape(log_text) '</pre>'];
end

function html = build_pseudoCT_section(parameters)
    html = '';
    
    % Extract from parameters
    affix = '';
    if isfield(parameters.io, 'output_affix')
        affix = parameters.io.output_affix;
    end
    if isfield(parameters.io, 'dir_debug_medium')
        debug_path = parameters.io.dir_debug_medium;
    else
        debug_path = fullfile(parameters.io.dir_output, 'debug', 'medium');
    end
    
    % 1. MAPPING ALGORITHMS TABLE FIRST
    html = [html, '<dl class="mapping-list">'];
    seg_fields = {'density', 'soundspeed', 'attenuation'};
    labels = {'Density', 'Sound speed', 'Attenuation'};

    for i = 1:3
        if isfield(parameters, 'pct') && isfield(parameters.pct, ['mapping_' seg_fields{i}])
            val = html_utils.escape(char(parameters.pct.(['mapping_' seg_fields{i}])));
            html = [html, sprintf('<dt class="inline-dt">%s mapping: <code>%s</code></dt>', labels{i}, val)];
        end
    end
    html = [html, '</dl>'];
    
    % NEW LINE BEFORE IMAGES
    html = [html, '<div style="height: 20px;"></div>'];
    
    % 2. pCT histograms
    pct_hist_path = fullfile(debug_path, sprintf('pCT_histograms%s.png', affix));
    img_html = html_utils.embed_image(pct_hist_path, 'pCT histograms', sprintf('pCT histograms [%s]', affix));
    if ~isempty(img_html)
        html = [html, img_html, '<div style="height: 15px;"></div>'];
    end

    % 3. KPLAN mapping - ONLY when pct_mapping_density == 'k-plan'
    if isfield(parameters, 'pct') && isfield(parameters.pct, 'mapping_density') && strcmp(parameters.pct.mapping_density, 'k-plan')
        kplan_path = fullfile(debug_path, 'pCT_hounsfield-density_kplan.png');
        img_html = html_utils.embed_image(kplan_path, 'KPLAN mapping', 'Hounsfield → Density (KPLAN)');
        if ~isempty(img_html)
            html = [html, img_html, '<div style="height: 15px;"></div>'];
        end
    end

    % 4. k-Wave mapping - ONLY when pct_mapping_density == 'k-wave'
    if isfield(parameters, 'pct') && isfield(parameters.pct, 'mapping_density') && strcmp(parameters.pct.mapping_density, 'k-wave')
        kwave_path = fullfile(debug_path, 'pCT_hounsfield-density_kwave.png');
        img_html = html_utils.embed_image(kwave_path, 'k-Wave mapping', 'Hounsfield → Density (k-Wave)');
        if ~isempty(img_html)
            html = [html, img_html, '<div style="height: 15px;"></div>'];
        end
    end
    
    % Fallback if no images
    if isempty(strtrim(html)) && ~any(ismember(fields, fieldnames(parameters)))
        html = '<p class="placeholder">No pCT configuration or images found</p>';
    end
    
    html = [html, '<p class="note"><strong>pCT:</strong> Hounsfield → acoustic properties via mappings</p>'];
end

%% ========================================================================
%  COLUMN DEFINITIONS
%  ========================================================================

function cols = get_acoustic_columns()
    cols = {'MI_tc', 'MI_brain', ...
            'Isppa_brain', 'Isppa_skull', 'Isppa_skin', ...
            'Psptp_brain', 'Psptp_skull', 'Psptp_skin', 'Ptp_target'};
end

function cols = get_thermal_columns()
    cols = {'maxT', 'maxT_brain', 'maxT_skull', 'maxT_skin', ...
            'riseT_brain', 'riseT_skull', 'riseT_skin', ...
            'CEM43_brain', 'CEM43_skull', 'CEM43_skin', ...
            'CEM43iso_brain', 'CEM43iso_skull', 'CEM43iso_skin', ...
            'endT', 'endT_brain', 'endT_skull', 'endT_skin', ...
            'rise_endT_brain', 'rise_endT_skull', 'rise_endT_skin', ...
            'maxCEM43', 'maxCEM43end', 'maxCEM43iso', 'maxCEM43isoend', ...
            'CEM43_end_brain', 'CEM43_end_skull', 'CEM43_end_skin', ...
            'CEM43iso_end_brain', 'CEM43iso_end_skull', 'CEM43iso_end_skin'};
end

function cols = get_acoustic_columns_water()
    cols = {'subject_id', 'freq_Hz', 'Isppa', 'Isppa_after_exitplane', ...
            'Psptp', 'Ptp_target', 'real_focal_distance_bowl_mm', ...
            'Ipa_target', 'Ipa_target_radius'};
end

function cols = get_thermal_columns_water()
    cols = {'maxT', 'endT', 'maxCEM43', 'maxCEM43end', 'maxCEM43iso', 'maxCEM43isoend'};
end

%% ========================================================================
%  LOG PARSING
%  ========================================================================

function log_path = find_log_file(parameters, subject_id, medium, affix)
% Find the most recent diary log file.
    log_path = '';
    if ~isfield(parameters, 'io') || ~isfield(parameters.io, 'dir_output') || ~isfolder(parameters.io.dir_output)
        return
    end

    pattern = sprintf('sub-%03d_%s_*%s.txt', subject_id, medium, affix);
    if isfield(parameters.io, 'dir_logs')
        logs_dir = parameters.io.dir_logs;
    else
        logs_dir = fullfile(parameters.io.dir_output, 'log');
    end
    files = dir(fullfile(logs_dir, pattern));
    if isempty(files), return; end

    [~, idx] = max([files.datenum]);
    log_path = fullfile(files(idx).folder, files(idx).name);
end

function data = parse_timer_lines(log_filepath)
% Parse timer lines from diary log. Returns struct array.
    data = struct('label', {}, 'duration_s', {}, 'delta_ram_gb', {}, ...
                  'peak_ram_gb', {}, 'delta_hdd_gb', {});

    fid = fopen(log_filepath, 'r');
    if fid == -1, return; end
    content = fread(fid, '*char')';
    fclose(fid);

    % Match timer stop lines
    % Format: ⏱ <label>  <time>s | ΔRAM <val>GB | PEAKRAM <val>GB | ΔHDD <val>GB (<val>MB) [#<n>]
    % char(9201) = U+23F1 = ⏱ (STOPWATCH), char(916) = U+0394 = Δ (DELTA)
    expr = [char(9201) '\s+(\S+)\s+([\d.]+)s\s+\|\s+' char(916) 'RAM\s+([-\d.]+)GB\s+\|\s+PEAKRAM\s+([\d.]+)GB\s+\|\s+' char(916) 'HDD\s+([-\d.]+)GB'];
    tokens = regexp(content, expr, 'tokens');

    for i = 1:length(tokens)
        t = tokens{i};
        entry.label = t{1};
        entry.duration_s = str2double(t{2});
        entry.delta_ram_gb = str2double(t{3});
        entry.peak_ram_gb = str2double(t{4});
        entry.delta_hdd_gb = str2double(t{5});
        data(end+1) = entry; %#ok<AGROW>
    end
end

%% ========================================================================
%  UTILITY FUNCTIONS
%  ========================================================================

function html = build_toc(parameters, is_layered, extra_html)
% Build a sticky top bar: brand, status dot, nav links, search, theme toggle.
% extra_html (optional) is placed before the theme toggle (e.g. style switcher).
    if nargin < 3; extra_html = ''; end
    html = '<nav class="toc" id="toc">';
    logo = html_utils.report_logo(26);
    if ~isempty(logo)
        html = [html '<a class="brand" href="#top">' logo '</a>'];
    else
        html = [html '<a class="brand" href="#top"><span class="mark" aria-hidden="true">' ...
            '<svg width="30" height="30" viewBox="0 0 40 40" fill="none">' ...
            '<path d="M4 20a16 16 0 0 1 32 0" stroke="var(--acoustic)" stroke-width="2" fill="none"/>' ...
            '<path d="M14 20a6 6 0 0 1 12 0" stroke="var(--thermal)" stroke-width="2" fill="none"/>' ...
            '<circle cx="20" cy="29" r="3" fill="var(--thermal)"/></svg></span>' ...
            '<span class="wm">PRE<b>STUS</b></span></a>'];
    end

    % Safety status dot: determine worst-case color
    % Green only when the table was read and every metric is within its
    % limit; a missing or unreadable table shows grey ('unknown'), never green.
    worst = 'unknown';
    try
        if isfield(parameters.io, 'filename_table') && isfile(parameters.io.filename_table)
            csv_table = read_metrics_table(parameters.io.filename_table);
            limits = get_risk_limits(is_layered, csv_table, report_temp_0(parameters));   % global-only limits for water runs
            worst = 'green';
            metric_names = fieldnames(limits);
            for i = 1:length(metric_names)
                name = metric_names{i};
                info = limits.(name);
                if ~isempty(csv_table) && ismember(name, csv_table.Properties.VariableNames)
                    val = csv_table.(name);
                    if isnumeric(val) && ~isempty(val)
                        c = risk_color(val(end), info.limit, risk_floor(info));
                        if strcmp(c, 'red')
                            worst = 'red';
                        elseif strcmp(c, 'amber') && ~strcmp(worst, 'red')
                            worst = 'amber';
                        end
                    end
                end
            end
        end
    catch ME
        % The report is still written; the dot says the status is unknown.
        worst = 'unknown';
        warn('PRESTUS:report:statusUnknown', 'NSR status not determined: %s', ME.message);
    end
    dot_colour = worst;
    if strcmp(worst, 'unknown'), dot_colour = 'ink-4'; end
    html = [html sprintf('<span class="toc-status" style="background:var(--%s);" title="Overall NSR status: %s"></span>', dot_colour, worst)];

    % Always-present links
    links = {
        'header',      'Header';
        'safety',      'NSR Assessment';
        'other',       'Other';
        'methods',     'Methods';
        'summary',     'Summary';
        'config',      'Config';
    };
    for i = 1:size(links, 1)
        html = [html sprintf('<a href="#%s">%s</a>', links{i,1}, links{i,2})];
    end

    % Medium properties (layered only)
    if is_layered
        html = [html '<a href="#medium">Medium</a>'];
    end

    % pCT (pCT only)
    if pct_skull_mapped(parameters)
        html = [html '<a href="#pseudoCT">pseudo-CT</a>'];
    end

    html = [html '<a href="#positioning">Positioning</a>'];
    html = [html '<a href="#acoustic">Acoustic</a>'];

    % Conditional links
    if isfield(parameters.modules, 'run_heating_sims') && parameters.modules.run_heating_sims
        html = [html '<a href="#thermal">Thermal</a>'];
    end
    if has_diagnostics(parameters, is_layered)
        html = [html '<a href="#debug">Diagnostics</a>'];
    end
    if is_layered
        html = [html '<a href="#posthoc">Post-hoc</a>'];
    end
    html = [html '<a href="#performance">Performance</a>'];
    html = [html '<a href="#log">Log</a>'];

    html = [html '<span class="toc-spacer"></span>'];
    html = [html '<label class="report-search hide-sm">' ...
        '<svg width="14" height="14" viewBox="0 0 24 24" fill="none"><circle cx="11" cy="11" r="7" stroke="currentColor" stroke-width="2"/><path d="m20 20-3.5-3.5" stroke="currentColor" stroke-width="2" stroke-linecap="round"/></svg>' ...
        '<input id="report-search" type="search" placeholder="Search&hellip;" autocomplete="off"></label>'];
    html = [html extra_html];
    html = [html '<button class="theme-btn" id="theme-btn" type="button" title="Toggle dark mode" aria-label="Toggle theme">' ...
        '<svg id="theme-sun" width="17" height="17" viewBox="0 0 24 24" fill="none"><circle cx="12" cy="12" r="4.5" stroke="currentColor" stroke-width="2"/><path d="M12 2v2M12 20v2M2 12h2M20 12h2M5 5l1.5 1.5M17.5 17.5 19 19M19 5l-1.5 1.5M6.5 17.5 5 19" stroke="currentColor" stroke-width="2" stroke-linecap="round"/></svg>' ...
        '<svg id="theme-moon" width="17" height="17" viewBox="0 0 24 24" fill="none" style="display:none"><path d="M21 12.8A9 9 0 1 1 11.2 3a7 7 0 0 0 9.8 9.8Z" stroke="currentColor" stroke-width="2" stroke-linejoin="round"/></svg>' ...
        '</button>'];

    html = [html '</nav>'];
end

function val = safe_field(s, field, default)
    if isfield(s, field)
        val = s.(field);
    else
        val = default;
    end
end

function html = config_row(html, label, value)
    html = [html sprintf('<tr><th>%s</th><td>%s</td></tr>', ...
        html_utils.escape(label), html_utils.escape(char(string(value))))];
end

%% ========================================================================
%  CSS STYLES
%  ========================================================================

function css = css_styles()
% Simulation-report CSS: the design system shared with the group report.
css = css_styles_base();
end

function cal = tx_calibration_fields(cal)
% tx_calibration with the current field names; outputs written before the
% rename carry only amp_kwave_verified / amp_kwave_ref_depth_mm
    if ~isfield(cal, 'amp_kwave_calibrated') && isfield(cal, 'amp_kwave_verified')
        cal.amp_kwave_calibrated = cal.amp_kwave_verified;
    end
    if ~isfield(cal, 'amp_kwave_nearest_depth_mm') && isfield(cal, 'amp_kwave_ref_depth_mm')
        cal.amp_kwave_nearest_depth_mm = cal.amp_kwave_ref_depth_mm;
    end
end

function t0 = report_temp_0(parameters)
% Baseline tissue temperatures (thermal.temp_0) for the maxT_* meters; struct() when unset
    t0 = struct();
    if isfield(parameters, 'thermal') && isfield(parameters.thermal, 'temp_0') && isstruct(parameters.thermal.temp_0)
        t0 = parameters.thermal.temp_0;
    end
end
