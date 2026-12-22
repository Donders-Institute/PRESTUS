function report_path = generate_uncertainty_report(parameters, affixes)
% GENERATE_UNCERTAINTY_REPORT  Generate an uncertainty-range HTML simulation report
%
% Loads acoustic and thermal CSV tables and heating .mat files from the
% simulation variants (UNCERTAINTY_VARIANTS: default, Temp-H, Temp-L, Trans-H,
% Trans-L) and writes a self-contained HTML report. Acoustic metrics are
% ranged over the Trans pair, thermal metrics over the Temp pair; colours
% follow the highest value of the default and that pair.
%
% Use as:
%   report_path = generate_uncertainty_report(parameters)
%   report_path = generate_uncertainty_report(parameters, affixes)
%
% Input:
%   parameters - (1,1) simulation parameters struct; parameters.io.dir_output
%                must point to the shared output folder; the optional
%                parameters.uncertainty.report_suffix (the default variant's
%                affix, e.g. '_desc-isppa030') is appended to the report file name;
%                with parameters.uncertainty.fov_reference_affix (the default
%                medium's partial-FOV repeat, simulation.uncertainty_fov =
%                'partial') the bound variants are reported as simulated for
%                the metrics a partial FOV estimates reliably, and without
%                bounds for the others (UNCERTAINTY_FOV_MISMATCH); the
%                comparison is written to
%                sub-NNN_<medium>_desc-uncertainty_fovmismatch<affix>.csv
%   affixes    - struct with one field per variant name (default: each
%                variant's descriptor, e.g. .temp_high = '_desc-temphigh')
%
% Output:
%   report_path - path to the generated HTML report file
%
% See also: GENERATE_SIMULATION_REPORT, GET_RISK_LIMITS, UNCERTAINTY_VARIANTS

arguments
    parameters  (1,1) struct
    affixes     (1,1) struct = default_affixes()
end

report_path = '';

try
    parameters = resolve_io_dirs(parameters);

    subject_id = parameters.subject_id;
    medium     = parameters.simulation.medium;
    output_dir = parameters.io.dir_output;

    % Determine whether this is a layered (tissue) simulation based on the
    % medium name. The modules.run_heating_sims flag reflects whether heating
    % was run in this particular pipeline call, NOT whether the medium is
    % tissue — so it must not be used here (the report stage always sets it
    % to 0, which would incorrectly trigger the free-water branch).
    is_layered = contains(medium, {'layered', 'phantom'});

    %% Load the variants' CSV tables
    variants        = uncertainty_variants();
    n_var           = numel(variants);
    variant_affixes = cellfun(@(n) affixes.(n), {variants.name}, 'UniformOutput', false);
    variant_labels  = {variants.label};

    tables = cell(1, n_var);
    for v = 1:n_var
        csv_path = fullfile(output_dir, ...
            sprintf('sub-%03d_%s%s.csv', subject_id, medium, variant_affixes{v}));
        if isfile(csv_path)
            try
                tables{v} = read_metrics_table(csv_path);
            catch ME
                % The report is still written without this input; the reason is shown.
                warn('PRESTUS:report:inputUnreadable', 'Report: %s not read: %s', 'variant metrics table', ME.message);
                tables{v} = [];
            end
        end
    end

    if all(cellfun(@isempty, tables))
        warn('generate_uncertainty_report:noData', ...
            'No output tables found in %s — report will be empty.', output_dir);
    end

    %% Partial-FOV mode: bounds only for the metrics a partial FOV estimates
    % reliably (simulation.uncertainty_fov = 'partial'; UNCERTAINTY_PIPELINE)
    fov = struct('active', false, 'unreliable', {{}});
    if isfield(parameters, 'uncertainty') && isfield(parameters.uncertainty, 'fov_reference_affix') && ...
            ~isempty(parameters.uncertainty.fov_reference_affix)
        [tables, fov] = assess_fov_variants(tables, variants, parameters, output_dir, affixes.default);
    end
    [variants.fov_unreliable] = deal(fov.unreliable);

    %% Load heating timeseries from .mat files (if available)
    % Only load the fields needed for the SVG timeseries plot to limit memory use.
    heating_fields = {'timeseries', 't_array_s', 'focal_plume_T', 'T_time'};
    heating = cell(1, n_var);
    for v = 1:n_var
        mat_path = fullfile(output_dir, 'cache', ...
            sprintf('sub-%03d_%s_heating_res%s.mat', subject_id, medium, variant_affixes{v}));
        if isfile(mat_path)
            try
                s = load(mat_path, 'results_heating');
                if isfield(s, 'results_heating')
                    % Copy only timeseries-relevant fields to avoid loading
                    % large temperature-volume arrays into memory.
                    h = struct();
                    for fi = 1:numel(heating_fields)
                        fn = heating_fields{fi};
                        if isfield(s.results_heating, fn)
                            h.(fn) = s.results_heating.(fn);
                        end
                    end
                    heating{v} = h;
                end
                clear s;
            catch ME
                % The report is still written without this input; the reason is shown.
                warn('PRESTUS:report:inputUnreadable', 'Report: %s not read: %s', 'variant heating results', ME.message);
                heating{v} = [];
            end
        end
    end

    %% Build HTML
    html_parts = {};
    html_parts{end+1} = '<!DOCTYPE html>';
    html_parts{end+1} = '<html lang="en">';
    html_parts{end+1} = '<head>';
    html_parts{end+1} = '<meta charset="UTF-8">';
    html_parts{end+1} = '<meta name="viewport" content="width=device-width, initial-scale=1.0">';
    html_parts{end+1} = sprintf('<title>PRESTUS Uncertainty Report — sub-%03d %s</title>', subject_id, medium);
    html_parts{end+1} = '<style>';
    html_parts{end+1} = css_styles();
    html_parts{end+1} = '</style>';
    html_parts{end+1} = '</head>';
    html_parts{end+1} = '<body>';

    % TOC
    html_parts{end+1} = build_toc(is_layered, any(~cellfun(@isempty, heating)), fov.active);

    % Header
    html_parts{end+1} = build_header(subject_id, medium, parameters, variants, variant_affixes);

    % NSR verdict over the variants (report.nsr_uncertainty_basis)
    try
        html_parts{end+1} = build_unc_banner(tables, variants, is_layered, parameters);
    catch ME
        html_parts{end+1} = html_utils.section_error('Non-significant risk verdict', ME);
    end

    % ITRUSST Non-Significant Risk Assessment (configured criteria, ranges)
    try
        html_parts{end+1} = build_safety_dashboard(tables, variants, is_layered, parameters);
    catch ME
        html_parts{end+1} = html_utils.section_error('ITRUSST Non-Significant Risk Assessment', ME);
    end

    % Other exposure metrics (bullet rows with ranges)
    try
        html_parts{end+1} = build_unc_other_metrics(tables, variants, is_layered, parameters);
    catch ME
        html_parts{end+1} = html_utils.section_error('Other exposure metrics', ME);
    end

    % Partial-FOV bound variants: which metrics have bounds
    if fov.active
        try
            html_parts{end+1} = html_utils.collapsible('Partial-FOV Bounds', ...
                build_fov_section(fov, variants), true, 'fov');
        catch ME
            html_parts{end+1} = html_utils.section_error('Partial-FOV Bounds', ME);
        end
    end

    % Pseudo-CT skull of the default variant against the bound variants' homogeneous skull
    if pct_skull_mapped(parameters)
        try
            html_parts{end+1} = html_utils.collapsible('Pseudo-CT Skull vs. Bounds', ...
                build_pct_bounds_section(parameters, variants, affixes.default), true, 'pct');
        catch ME
            html_parts{end+1} = html_utils.section_error('Pseudo-CT Skull vs. Bounds', ME);
        end
    end

    % Acoustic summary
    try
        html_parts{end+1} = html_utils.collapsible('Acoustic Results', ...
            build_acoustic_section(tables, variants, variant_affixes, parameters, subject_id, medium, is_layered), ...
            true, 'acoustic');
    catch ME
        html_parts{end+1} = html_utils.section_error('Acoustic Results', ME);
    end

    % Thermal summary — show whenever heating data or thermal table columns exist,
    % regardless of medium name.
    has_thermal = any(~cellfun(@isempty, heating)) || ...
        (any(~cellfun(@isempty, tables)) && is_layered);
    if has_thermal
        try
            html_parts{end+1} = html_utils.collapsible('Thermal Results', ...
                build_thermal_section(tables, heating, variants, variant_affixes, parameters, subject_id, medium), ...
                true, 'thermal');
        catch ME
            html_parts{end+1} = html_utils.section_error('Thermal Results', ME);
        end
    end

    % Side-by-side intensity images
    try
        html_parts{end+1} = html_utils.collapsible('Additional Maps', ...
            build_images_section(variants, variant_affixes, parameters, subject_id, medium, is_layered), ...
            true, 'images');
    catch ME
        html_parts{end+1} = html_utils.section_error('Additional Maps', ME);
    end

    % Methods text and references (data set of the bounds)
    try
        html_parts{end+1} = html_utils.collapsible('Methods', ...
            build_unc_methods(parameters, variants, fov), false, 'methods');
    catch ME
        html_parts{end+1} = html_utils.section_error('Methods', ME);
    end

    % Timing summary
    try
        timing_html = build_timing_section(parameters, variants);
        if ~isempty(timing_html)
            html_parts{end+1} = html_utils.collapsible('Pipeline Timing', timing_html, false, 'timing');
        end
    catch ME
        html_parts{end+1} = html_utils.section_error('Pipeline Timing', ME);
    end

    % Raw data tables
    try
        html_parts{end+1} = html_utils.collapsible('Raw Data Tables', ...
            build_tables_section(tables, variant_labels, is_layered), ...
            false, 'tables');
    catch ME
        html_parts{end+1} = html_utils.section_error('Raw Data Tables', ME);
    end

    % Footer
    html_parts{end+1} = '<footer>';
    html_parts{end+1} = sprintf('<p>Generated by PRESTUS uncertainty report — %s</p>', ...
        datestr(now, 'yyyy-mm-dd HH:MM:SS'));
    html_parts{end+1} = '</footer>';
    html_parts{end+1} = html_utils.lightbox();
    html_parts{end+1} = report_scripts.common();
    html_parts{end+1} = '</body>';
    html_parts{end+1} = '</html>';

    %% Write file
    % Named after the default variant's affix: one report per base affix and,
    % for nested sweeps, per sweep point (UNCERTAINTY_PIPELINE).
    report_suffix = '';
    if isfield(parameters, 'uncertainty') && isfield(parameters.uncertainty, 'report_suffix')
        report_suffix = parameters.uncertainty.report_suffix;
    end
    report_filename = sprintf('sub-%03d_%s_desc-uncertainty_report%s.html', ...
        subject_id, medium, report_suffix);
    report_path = fullfile(output_dir, report_filename);
    fid = fopen(report_path, 'w', 'n', 'UTF-8');
    if fid == -1
        warn('generate_uncertainty_report:fileOpen', 'Cannot open %s for writing.', report_path);
        return
    end
    fprintf(fid, '%s\n', html_parts{:});
    fclose(fid);
    fprintf('Uncertainty report saved to: %s\n', report_path);

catch ME
    warn('generate_uncertainty_report:failed', ...
        'Report generation failed: %s\n%s', ME.message, getReport(ME, 'extended'));
    report_path = '';
end

end

%% ========================================================================
%  SECTION BUILDERS
%% ========================================================================

function affixes = default_affixes()
    affixes = struct();
    for v = uncertainty_variants()
        affixes.(v.name) = v.desc;
    end
end

function [tables, fov] = assess_fov_variants(tables, variants, parameters, output_dir, default_affix)
% Partial-FOV mode: the bound variants ran in the partial acoustic FOV, the
% default on the whole grid. The default medium's two runs tell, per metric,
% whether a partial FOV estimates it reliably (UNCERTAINTY_FOV_MISMATCH). The
% bound variants keep their simulated values for reliable metrics; for the
% others their values are removed (NaN), so no table, card, or verdict shows
% a bound for them, and fov.unreliable lists them. Writes the comparison and
% the bound variants' simulated values to
% sub-NNN_<medium>_desc-uncertainty_fovmismatch<affix>.csv.
    fov = struct('active', true, 'ok', false, 'mismatch', [], 'csv', '', 'unreliable', {{}}, ...
                 'reference_affix', parameters.uncertainty.fov_reference_affix, 'message', '');
    subject_id = parameters.subject_id;
    medium     = char(parameters.simulation.medium);
    ref_csv = fullfile(output_dir, sprintf('sub-%03d_%s%s.csv', subject_id, medium, fov.reference_affix));
    i_def   = find(strcmp({variants.name}, 'default'));
    if ~isfile(ref_csv) || isempty(tables{i_def})
        fov.message = sprintf(['The default medium''s whole-grid or partial-FOV table is missing ' ...
            '(%s): no metric could be checked, so the report shows no bounds.'], ref_csv);
        warn('generate_uncertainty_report:fovReference', '%s', fov.message);
        names = {};
        for v = 1:numel(tables)
            if v ~= i_def && ~isempty(tables{v})
                names = union(names, tables{v}.Properties.VariableNames);
            end
        end
        fov.unreliable = reshape(names, 1, []);
        tables = drop_bound_values(tables, i_def, fov.unreliable);
        return
    end
    temp_0 = 37;
    if isfield(parameters, 'thermal') && isfield(parameters.thermal, 'temp_0')
        temp_0 = parameters.thermal.temp_0;
    end
    mismatch = uncertainty_fov_mismatch(tables{i_def}, read_metrics_table(ref_csv), temp_0);

    out = mismatch;
    for v = 1:numel(variants)
        if v == i_def || isempty(tables{v})
            continue
        end
        out.(variants(v).name) = reshape(metric_values(tables(v), mismatch.metric), [], 1);
    end
    fov.unreliable = mismatch.metric(~mismatch.reliable)';
    % Bound-variant columns the comparison cannot check (absent from a default table)
    for v = 1:numel(tables)
        if v ~= i_def && ~isempty(tables{v})
            extra = setdiff(tables{v}.Properties.VariableNames, mismatch.metric);
            extra = extra(cellfun(@(n) isnumeric(tables{v}.(n)), extra));
            fov.unreliable = union(fov.unreliable, extra, 'stable');
        end
    end
    fov.unreliable = reshape(fov.unreliable, 1, []);   % a row: FOR loops over its columns
    tables = drop_bound_values(tables, i_def, fov.unreliable);
    fov.mismatch = out;
    fov.ok       = true;
    fov.csv      = fullfile(output_dir, sprintf('sub-%03d_%s_desc-uncertainty_fovmismatch%s.csv', ...
        subject_id, medium, default_affix));
    try
        writetable(out, fov.csv);
    catch ME
        warn('generate_uncertainty_report:fovCsv', 'Cannot write %s: %s', fov.csv, ME.message);
    end
end

function tables = drop_bound_values(tables, i_def, names)
% NaN for the listed numeric metrics in every table but the default's.
    for v = 1:numel(tables)
        if v == i_def || isempty(tables{v})
            continue
        end
        for n = reshape(intersect(names, tables{v}.Properties.VariableNames), 1, [])
            if isnumeric(tables{v}.(n{1}))
                tables{v}.(n{1}) = NaN(size(tables{v}.(n{1})));
            end
        end
    end
end

function tf = fov_unreliable(variants, name)
% True when a partial FOV cannot estimate this metric's bounds (ASSESS_FOV_VARIANTS).
    tf = isfield(variants, 'fov_unreliable') && ~isempty(variants) && ...
        any(strcmp(name, variants(1).fov_unreliable));
end

function html = build_fov_section(fov, variants)
% Explains the reliability criterion and lists each metric's default-medium difference.
    bound_labels = strjoin({variants(~strcmp({variants.name}, 'default')).label}, ', ');
    html = sprintf(['<p>The default variant ran on the whole grid; %s ran in the partial acoustic ' ...
        'FOV. The default medium was repeated in that FOV (affix <code>%s</code>).</p>'], ...
        html_utils.escape(bound_labels), html_utils.escape(fov.reference_affix));
    if ~fov.ok
        html = [html sprintf('<p style="color:#b91c1c;font-weight:600;">%s</p>', html_utils.escape(fov.message))];
        return
    end
    html = [html '<p>An intensity, pressure, MI, temperature, thermal-dose, or TIC metric whose ' ...
        'default-medium value in the partial FOV lies within 5&#8201;% of the whole-grid value is estimated ' ...
        'reliably: its bounds are shown as simulated, without correction. Above 5&#8201;%, or when the ' ...
        'difference cannot be computed, a partial FOV cannot estimate the metric reliably, and the report ' ...
        'shows no bounds for it (<em>not reliable in the partial FOV</em>). Focus geometry (position, ' ...
        'distance, size, and volume) never gets bounds: a bound that moves or splits the focus can make ' ...
        'the partial FOV find another peak even when the default medium agrees. Absolute temperatures are ' ...
        'compared by their rise above baseline. In a whole-grid validation (one head, two placements), ' ...
        'every metric meeting this criterion was within 3.8&#8201;% of the whole grid in all four bound ' ...
        'variants. Metrics that typically fail it are means over a tissue (the FOV cuts the tissue) and ' ...
        'target and air-cavity metrics. To obtain bounds for them, run the variants on the whole grid ' ...
        '(<code>simulation.uncertainty_fov: config</code>).</p>'];
    m = fov.mismatch;
    show = (isfinite(m.full) | isfinite(m.fov)) & ~ismember(m.metric, {'subject_id', 'freq_Hz'});
    html = [html '<div class="table-wrapper"><table class="data-table"><thead><tr><th>Metric</th>' ...
        '<th>Default, whole grid</th><th>Default, partial FOV</th><th>Difference</th><th>Bounds</th>' ...
        '</tr></thead><tbody>'];
    for r = find(show)'
        if isfinite(m.diff_pct(r))
            d = sprintf('%+.2f %%', m.diff_pct(r));
            if strcmp(m.kind{r}, 'rise'); d = [d ' (rise)']; end
        else
            d = 'N/A';
        end
        if m.reliable(r)
            b = 'shown as simulated';
        elseif strcmp(m.kind{r}, 'geometry')
            b = '<strong>not reliable in the partial FOV</strong> (geometry)';
        else
            b = '<strong>not reliable in the partial FOV</strong>';
        end
        html = [html sprintf('<tr><td><strong>%s</strong></td><td>%.4g</td><td>%.4g</td><td>%s</td><td>%s</td></tr>', ...
            html_utils.escape(m.metric{r}), m.full(r), m.fov(r), d, b)]; %#ok<AGROW>
    end
    html = [html '</tbody></table></div>'];
    [~, name, ext] = fileparts(fov.csv);
    html = [html sprintf(['<p>The comparison, with each bound variant''s simulated values (also those not ' ...
        'shown): <code>%s</code>.</p>'], html_utils.escape([name ext]))];
end

function trio = pair_trio(variants, pair)
% Indices [high, default, low] of a pair ('temp' | 'trans') in variants.
    trio = [find(strcmp({variants.pair}, pair) & strcmp({variants.bound}, 'high')), ...
            find(strcmp({variants.name}, 'default')), ...
            find(strcmp({variants.pair}, pair) & strcmp({variants.bound}, 'low'))];
end

function pair = metric_pair(name)
% Thermal metrics are ranged over the Temp pair, all others over the Trans pair.
    if ~isempty(regexp(name, '^(maxT|riseT|endT|CEM43)', 'once'))
        pair = 'temp';
    else
        pair = 'trans';
    end
end

function label = pair_label(pair)
    label = [upper(pair(1)) pair(2:end)];
end

function vals = metric_values(tables, name)
% Last row of column name in each variant's table (NaN when absent). A cell
% array of names with one table gives one value per name.
    if iscell(name)
        vals = cellfun(@(n) metric_values(tables, n), name);
        return
    end
    vals = NaN(1, numel(tables));
    for v = 1:numel(tables)
        if ~isempty(tables{v}) && ismember(name, tables{v}.Properties.VariableNames)
            col = tables{v}.(name);
            if isnumeric(col) && ~isempty(col)
                vals(v) = col(end);
            end
        end
    end
end

function html = build_header(subject_id, medium, parameters, variants, variant_affixes)
    html = '<section class="report-section" id="header">';
    html = [html '<h1>PRESTUS Uncertainty Report</h1>'];
    html = [html '<table class="info-table">'];
    html = [html sprintf('<tr><th>Subject</th><td>sub-%03d</td></tr>', subject_id)];
    html = [html sprintf('<tr><th>Medium</th><td>%s</td></tr>', html_utils.escape(medium_label(medium)))];
    for v = 1:numel(variants)
        html = [html sprintf('<tr><th>%s affix</th><td><code>%s</code></td></tr>', ...
            html_utils.escape(variants(v).label), html_utils.escape(variant_affixes{v}))]; %#ok<AGROW>
    end
    edits = edited_bounds(parameters, variants);
    try
        src = uncertainty_bounds_source();
        src_html = sprintf('%s (%s; <a href="%s" target="_blank" rel="noopener">%s</a>)', ...
            html_utils.escape(src.name), html_utils.escape(src.dataset_short), src.url, src.url);
    catch ME
        warn('generate_uncertainty_report:boundsSource', 'Data set of the bounds not read: %s', ME.message);
        src_html = 'config/uncertainty/ (data set not identified)';
    end
    if isempty(edits)
        html = [html sprintf('<tr><th>Variant bounds</th><td>ITRUSST bounds from %s, unchanged</td></tr>', src_html)];
    else
        html = [html sprintf(['<tr><th>Variant bounds</th><td style="color:#b91c1c;font-weight:600;">' ...
            'ITRUSST bounds from %s, edited (simulation.uncertainty_overrides): %s. These variants no ' ...
            'longer bracket the ITRUSST bounds.</td></tr>'], src_html, html_utils.escape(strjoin(edits, '; ')))];
    end
    html = [html sprintf('<tr><th>Output dir</th><td>%s</td></tr>', html_utils.escape(parameters.io.dir_output))];
    html = [html sprintf('<tr><th>Generated</th><td>%s</td></tr>', datestr(now, 'yyyy-mm-dd HH:MM:SS'))];
    html = [html '</table>'];
    html = [html '</section>'];
end

function html = build_unc_methods(parameters, variants, fov)
% Manuscript-ready description of the uncertainty analysis, citing the data set
% of the bounds (UNCERTAINTY_BOUNDS_SOURCE) and the paper that derives the
% variants. PRESTUS and the data set share author and year, so they are
% lettered (2026a, 2026b) when both are cited.
    src   = uncertainty_bounds_source();
    esc   = @html_utils.escape;
    prestus_short = 'Kosciessa et al., 2026';
    data_short    = src.dataset_short;
    if strcmp(data_short, prestus_short)
        prestus_short = [prestus_short 'a'];
        data_short    = [data_short 'b'];
    end
    heat_any = any([variants(~strcmp({variants.name}, 'default')).heating]) && ...
        isfield(parameters, 'modules') && isfield(parameters.modules, 'run_heating_sims') && ...
        logical(parameters.modules.run_heating_sims);
    txt = sprintf(['<strong>Uncertainty analysis.</strong> To bracket the effect of uncertain tissue ' ...
        'properties, the simulation was repeated with PRESTUS (%s) for four media besides the default ' ...
        'medium, following the ITRUSST tissue-property bounds (%s). Temp-H and Temp-L took, per brain and ' ...
        'skull property, the lower or upper bound that maximises or minimises brain heating; Trans-H and ' ...
        'Trans-L took, per acoustic property, the bound that maximises or minimises brain intensity. ' ...
        'Bounds were taken from %s (%s; %s). Attenuation and absorption bounds at 500&#8201;kHz were ' ...
        'converted to coefficients at 1&#8201;MHz assuming a linear frequency dependence (y&#8201;=&#8201;1), ' ...
        'and the skull bound was applied to all skull compartments.'], ...
        esc(prestus_short), esc(src.paper_short), esc(src.name), esc(data_short), src.url);
    if heat_any
        txt = [txt ' The Trans variants were simulated acoustically only.'];
    else
        txt = [txt ' No thermal simulations were run.'];
    end
    edits = edited_bounds(parameters, variants);
    if ~isempty(edits)
        txt = [txt sprintf(' The following bound values were edited: %s.', esc(strjoin(edits, '; ')))];
    end
    if pct_skull_mapped(parameters)
        txt = [txt ' The default variant mapped skull properties from a pseudo-CT; the bound variants ' ...
            'kept its head geometry with a homogeneous skull at the bound values.'];
    end
    if fov.active
        txt = [txt ' The default variant was simulated on the whole grid and the bound variants in a ' ...
            'partial acoustic field of view. Bounds are reported, as simulated, only for intensity, pressure, ' ...
            'mechanical-index, temperature, thermal-dose, and thermal-index metrics whose default-medium value ' ...
            'in the partial field of view was within 5&#8201;% of the whole-grid value; no bounds are reported ' ...
            'for the other metrics or for focus geometry.'];
    end

    refs = { ...
        ['Kosciessa, J. Q., Chetverikov, A., Cornelissen, M., van der Zee, K., Carpino, E., Wimmers, M., ' ...
         'Adelh&ouml;fer, N., Meijer, S., &amp; Verhagen, L. (2026). PRESTUS. <em>Zenodo</em>. ' ...
         '<a href="https://doi.org/10.5281/zenodo.15095860" target="_blank" rel="noopener">' ...
         'https://doi.org/10.5281/zenodo.15095860</a>'], ...
        src.dataset_html, src.paper_html};
    html = ['<div class="methods-toolbar">' ...
            '<button type="button" class="filter-btn methods-copy" data-refs="0">Copy methods text</button>' ...
            '<button type="button" class="filter-btn methods-copy" data-refs="1">Copy text + references</button>' ...
            '<span class="methods-copy-status" aria-live="polite"></span>' ...
            '</div>' ...
            '<div class="boilerplate-text" id="methods-text"><p>' txt '</p></div>' ...
            '<details class="boilerplate-refs" id="methods-refs">' ...
            '<summary class="boilerplate-refs-toggle">References</summary>' ...
            '<ol class="boilerplate-ref-list">' sprintf('<li>%s</li>', refs{:}) '</ol>' ...
            '</details>'];
end

function edits = edited_bounds(parameters, variants)
% 'Temp-H brain.sound_speed = 1560' per value in simulation.uncertainty_overrides.
    edits = {};
    if ~isfield(parameters, 'simulation') || ~isfield(parameters.simulation, 'uncertainty_overrides') || ...
            ~isstruct(parameters.simulation.uncertainty_overrides)
        return
    end
    ov = parameters.simulation.uncertainty_overrides;
    for v = variants(:)'
        if ~isfield(ov, v.name) || ~isstruct(ov.(v.name))
            continue
        end
        for t = fieldnames(ov.(v.name))'
            props = ov.(v.name).(t{1});
            if ~isstruct(props); continue; end
            for q = fieldnames(props)'
                edits{end+1} = sprintf('%s %s.%s = %g', v.label, t{1}, q{1}, props.(q{1})); %#ok<AGROW>
            end
        end
    end
end

function [limits, crit] = unc_limits(tables, variants, is_layered, parameters)
% Limits (TIC level from the default run's CSV) and configured NSR criteria.
    i_def = find(strcmp({variants.name}, 'default'), 1);
    T = table();
    if ~isempty(i_def) && ~isempty(tables{i_def}); T = tables{i_def}; end
    limits = get_risk_limits(is_layered, T, unc_temp_0(parameters));
    crit = nsr_criteria(parameters, is_layered);
end

function t0 = unc_temp_0(parameters)
    t0 = struct();
    if isfield(parameters, 'thermal') && isfield(parameters.thermal, 'temp_0') && isstruct(parameters.thermal.temp_0)
        t0 = parameters.thermal.temp_0;
    end
end

function idx = unc_basis_variants(variants, metric, basis)
% Variant indices that judge a metric: default only, or default plus its bound pair.
    trio = pair_trio(variants, metric_pair(metric));
    if strcmp(basis, 'default')
        idx = trio(2);
    else
        idx = trio;
    end
end

function v = unc_value(tables, name, vi)
    vals = metric_values(tables, name);
    v = vals(vi);
end

function [status, txt] = unc_category(o, limits, tables, variants, basis)
% Status of one criterion over the basis variants, with a banner text.
    keys = o.metrics(isfield(limits, o.metrics));
    if isempty(keys)
        status = 'na'; txt = 'not available for this medium'; return
    end
    idx = unc_basis_variants(variants, keys{1}, basis);
    st = cell(1, numel(idx)); tx = cell(1, numel(idx));
    for j = 1:numel(idx)
        [st{j}, tx{j}] = nsr_status(o, limits, @(k) unc_value(tables, k, idx(j)));
    end
    labels = {variants(idx).label};
    is_def = idx == find(strcmp({variants.name}, 'default'), 1);
    if strcmp(basis, 'default')
        status = st{1}; txt = [tx{1} ' (default run)'];
        return
    end
    if all(strcmp(st, 'na'))
        status = 'na'; txt = tx{1}; return
    end
    parts = {};
    if any(strcmp(st, 'notmet'))
        status = 'notmet';
        parts{end+1} = ['above in ' unc_join(labels(strcmp(st, 'notmet')))];
    else
        status = 'met';
    end
    if any(strcmp(st, 'met')); parts{end+1} = ['met in ' unc_join(labels(strcmp(st, 'met')))]; end
    if any(strcmp(st, 'na'))
        if fov_unreliable(variants, keys{1})
            parts{end+1} = ['not reliable in the partial FOV for ' unc_join(labels(strcmp(st, 'na')))];
        else
            parts{end+1} = ['no data in ' unc_join(labels(strcmp(st, 'na')))];
        end
    end
    txt = sprintf('%s %s (default: %s)', o.label, strjoin(parts, '; '), tx{is_def});
end

function s = unc_join(c)
    switch numel(c)
        case 0, s = '';
        case 1, s = c{1};
        case 2, s = [c{1} ' and ' c{2}];
        otherwise, s = [strjoin(c(1:end-1), ', ') ', and ' c{end}];
    end
end

function html = build_unc_banner(tables, variants, is_layered, parameters)
% Verdict for the configured criteria over the uncertainty variants
% (report.nsr_uncertainty_basis: range = default and bound pair; default = default run).
    [limits, crit] = unc_limits(tables, variants, is_layered, parameters);
    basis = crit.uncertainty_basis;
    [ms, mtxt] = unc_category(crit.mechanical.option, limits, tables, variants, basis);
    [ts, ttxt] = unc_category(crit.thermal.option, limits, tables, variants, basis);
    sub = sprintf('Mechanical: %s. Thermal: %s.', mtxt, ttxt);
    if strcmp(basis, 'range')
        scope = 'across the investigated range';
        applied = [crit.mechanical.option.metrics(:); crit.thermal.option.metrics(:)];
        applied = applied(isfield(limits, applied));
        unrel = applied(cellfun(@(k) fov_unreliable(variants, k), applied));
        if ~isempty(unrel)
            scope = 'in the default run and the bounds a partial FOV estimates reliably';
            sub = [sub sprintf(' Bounds not reliable in the partial FOV, so not judged: %s.', ...
                html_utils.escape(strjoin(unrel', ', ')))];
        end
    else
        scope = 'in the default run';
    end
    if any(strcmp({ms, ts}, 'notmet'))
        cls = 'review';
        title = sprintf('Above the applied ITRUSST NSR level %s: inspect NSR adherence', scope);
        sub = [sub ' This is not by itself a failed safety check; the levels are not safety limits per se.'];
    elseif all(strcmp({ms, ts}, 'na'))
        cls = 'review'; title = 'NSR status not determined';
    elseif any(strcmp({ms, ts}, 'na'))
        cls = 'pass'; title = sprintf('Within the evaluated ITRUSST non-significant-risk levels %s', scope);
    else
        cls = 'pass'; title = sprintf('Within ITRUSST non-significant-risk levels %s', scope);
    end
    sub = [sub sprintf(' Basis: <code>report.nsr_uncertainty_basis: %s</code>.', basis)];
    html = sprintf('<div class="verdict %s no-glyph"><div><h2>%s</h2><p>%s</p></div>', cls, html_utils.escape(title), sub);
    html = [html '<div class="tally">' unc_tally(ms, 'Mechanical') unc_tally(ts, 'Thermal') '</div></div>'];
end

function s = unc_tally(status, label)
    switch status
        case 'met',    s = sprintf('<div class="t g crit"><div class="n">Met</div><div class="l">%s</div></div>', label);
        case 'notmet', s = sprintf('<div class="t r crit"><div class="n">Above</div><div class="l">%s</div></div>', label);
        otherwise,     s = sprintf('<div class="t na crit"><div class="n">N/A</div><div class="l">%s</div></div>', label);
    end
end

function html = build_safety_dashboard(tables, variants, is_layered, parameters)
% Cards of the configured ITRUSST criteria (report.nsr_mechanical,
% report.nsr_thermal): default value, range over the metric's bound pair, and
% the variant ticks; tick boxes show the other thermal criteria. Border colour
% follows report.nsr_uncertainty_basis (range: worst variant; default: default run).
    [limits, crit] = unc_limits(tables, variants, is_layered, parameters);
    basis = crit.uncertainty_basis;
    html = '<section class="report-section" id="safety">';
    html = [html '<h2>ITRUSST Non-Significant Risk Assessment</h2>'];
    if strcmp(basis, 'range')
        basis_txt = 'Card borders follow the highest of the default and the bound pair (whole investigated range).';
    else
        basis_txt = 'Card borders follow the default run; the bounds are shown but not judged.';
    end
    html = [html sprintf(['<p class="crit-note">Values shown for the <strong>default</strong> variant; ranges span the ' ...
        'Trans pair (acoustic metrics) or the Temp pair (thermal metrics). %s</p>'], basis_txt)];
    html = [html '<p class="crit-note">' ...
        '<span class="marker-key"><span class="safety-bar-marker safety-bar-marker--default"></span>default</span>' ...
        '<span class="marker-key"><span class="safety-bar-marker safety-bar-marker--low"></span>low bound (-L)</span>' ...
        '<span class="marker-key"><span class="safety-bar-marker safety-bar-marker--high"></span>high bound (-H)</span>' ...
        '<span class="marker-key"><span class="safety-bar-limit" style="position:relative;display:inline-block;height:12px;transform:none"></span>ITRUSST level</span></p>'];

    m = crit.mechanical.option;
    html = [html sprintf(['<div class="dash-group-label mech"><span class="dot"></span><span class="t">Mechanical</span>' ...
        '<span class="s">applied: %s (<code>report.nsr_mechanical</code>)</span></div>'], m.label)];
    html = [html unc_grid(m.metrics(isfield(limits, m.metrics)), limits, tables, variants, basis)];

    t = crit.thermal.option;
    html = [html sprintf(['<div class="dash-group-label th"><span class="dot"></span><span class="t">Thermal</span>' ...
        '<span class="s">applied: %s (<code>report.nsr_thermal</code>)</span></div>'], t.label)];
    html = [html '<p class="crit-note">The ITRUSST thermal criteria are alternatives: one met criterion suffices. ' ...
        'The verdict uses the configured criterion only. Tick the others to inspect them; this does not change the verdict.</p>'];
    opts = crit.thermal.options;
    html = [html nsr_crit_boxes(opts, {t.key}, t.key, 'th-')];
    for i = 1:numel(opts)
        o = opts(i);
        if strcmp(o.key, t.key)
            tag = '<span class="crit-tag">applied</span>'; hid = '';
        else
            tag = '<span class="crit-tag off">inspection only</span>'; hid = ' hidden';
        end
        html = [html sprintf(['<div class="crit-group" data-group="th-%s"%s>' ...
            '<div class="crit-head"><b>%s</b> <span>%s</span> %s</div>'], o.key, hid, o.label, o.rule, tag)]; %#ok<AGROW>
        keys = o.metrics(isfield(limits, o.metrics));
        if isempty(keys)
            html = [html '<p class="placeholder">Not available for this medium.</p>']; %#ok<AGROW>
        else
            html = [html unc_grid(keys, limits, tables, variants, basis)]; %#ok<AGROW>
        end
        html = [html '</div>']; %#ok<AGROW>
    end
    html = [html '<p class="safety-footnote">NSR levels per ITRUSST consensus (Aubry et al., 2025, Table 1); ' ...
        'not safety limits per se. Border: green &lt; 50% of the level, amber 50&ndash;100% (<em>near level</em>), ' ...
        'red above (<em>above level</em>). Bar: range over the default and the bound pair. ' ...
        'Ticks: &#x25A0;&nbsp;black&nbsp;=&nbsp;default, ' ...
        '<span style="color:#b91c1c">&#x25A0;</span>&nbsp;red&nbsp;=&nbsp;high (Temp-H / Trans-H), ' ...
        '<span style="color:#2563eb">&#x25A0;</span>&nbsp;blue&nbsp;=&nbsp;low (Temp-L / Trans-L); grey line = NSR level. ' ...
        'Temperatures are shown as rises in &deg;C.</p>'];
    html = [html '</section>'];
end

function html = unc_grid(keys, limits, tables, variants, basis)
    html = '<div class="safety-grid">';
    for i = 1:numel(keys)
        html = [html unc_card(keys{i}, limits.(keys{i}), tables, variants, basis)]; %#ok<AGROW>
    end
    html = [html '</div>'];
end

function html = unc_card(name, info, tables, variants, basis)
% One card: default value, the bound pair's range, a bar over that range with
% low / default / high ticks and the NSR level.
    pair = metric_pair(name);
    trio = pair_trio(variants, pair);
    vals = metric_values(tables, name);
    high_val = vals(trio(1)); display_val = vals(trio(2)); low_val = vals(trio(3));
    if strcmp(basis, 'range')
        color_val = max([high_val, display_val, low_val], [], 'omitnan');
    else
        color_val = display_val;
    end
    color = risk_color(color_val, info.limit, risk_floor(info));
    switch color
        case 'amber', status_txt = ' &middot; <span class="risk-status">near level</span>';
        case 'red',   status_txt = ' &middot; <span class="risk-status">above level</span>';
        otherwise,    status_txt = '';
    end
    unit = html_utils.escape(info.unit);
    html = sprintf('<div class="safety-card safety-%s">', color);
    html = [html sprintf('<div class="safety-label"><span>%s</span></div>', risk_label_html(info.label))];
    if isnan(display_val)
        html = [html '<div class="safety-value">N/A</div><div class="risk-limit">No data</div></div>'];
        return
    end
    html = [html sprintf('<div class="safety-value">%.3g</div>', display_val)];
    if fov_unreliable(variants, name)
        html = [html sprintf('<div class="risk-limit">%s-H/L: not reliable in the partial FOV</div>', pair_label(pair))];
    elseif ~isnan(high_val) && ~isnan(low_val)
        html = [html sprintf('<div class="risk-limit">%s-H/L: %.3g&ndash;%.3g %s</div>', ...
            pair_label(pair), min(low_val, high_val), max(low_val, high_val), unit)];
    end
    if isinf(info.limit)
        html = [html sprintf('<div class="risk-limit">%s informational</div></div>', unit)];
        return
    end
    html = [html sprintf('<div class="risk-limit">level %.3g %s%s</div>', info.limit, unit, status_txt)];
    fin = [high_val, display_val, low_val]; fin = fin(~isnan(fin));
    scale_min = risk_floor(info);
    scale_max = max([fin, info.limit]);
    if scale_max <= scale_min; scale_max = scale_min + 1; end
    rng = scale_max - scale_min;
    p = @(x) min(max((x - scale_min) / rng * 100, 0), 100);
    html = [html sprintf('<div class="safety-bar-track"><div class="safety-bar" style="left:%.1f%%;width:%.1f%%"></div>', ...
        p(min(fin)), max(p(max(fin)) - p(min(fin)), 0))];
    html = [html sprintf('<div class="safety-bar-limit" style="left:%.1f%%"></div>', p(info.limit))];
    % shape codes the variant (default tick, low circle, high diamond); the title names it on hover
    marks = {low_val, 'low', [pair_label(pair) '-L']; display_val, 'default', 'Default'; high_val, 'high', [pair_label(pair) '-H']};
    for k = 1:3
        if ~isnan(marks{k, 1})
            html = [html sprintf('<div class="safety-bar-marker safety-bar-marker--%s" style="left:%.1f%%" title="%s: %.3g %s"></div>', ...
                marks{k, 2}, p(marks{k, 1}), marks{k, 3}, marks{k, 1}, unit)]; %#ok<AGROW>
        end
    end
    html = [html '</div></div>'];
end

function html = build_unc_other_metrics(tables, variants, is_layered, parameters)
% Other exposure metrics as bullet rows: bar over the bound pair's range with
% a default tick, against the ITRUSST level (not applied) or the group maximum.
    [limits, crit] = unc_limits(tables, variants, is_layered, parameters);
    groups = crit.other.groups;
    keep = arrayfun(@(g) any(isfield(limits, g.metrics)), groups);
    groups = groups(keep);
    html = '<section class="report-section" id="other"><h2>Other exposure metrics</h2>';
    if isempty(groups)
        html = [html '<p class="placeholder">No additional metrics.</p></section>'];
        return
    end
    html = [html '<p class="crit-note">Shown for reference; not used for the NSR verdict. ' ...
        'Groups shown at opening: <code>report.other_metrics</code>.</p>'];
    html = [html nsr_crit_boxes(groups, crit.other.shown, '', 'o-')];
    for i = 1:numel(groups)
        g = groups(i);
        keys = g.metrics(isfield(limits, g.metrics));
        has_level = any(cellfun(@(k) isfinite(limits.(k).limit), keys));
        hid = '';
        if ~any(strcmp(g.key, crit.other.shown)); hid = ' hidden'; end
        note = '';
        if ~has_level; note = ' <span>bars: range over the bound pair, relative to the highest value in this group</span>'; end
        html = [html sprintf('<div class="crit-group" data-group="o-%s"%s><div class="crit-head"><b>%s</b>%s</div>', ...
            g.key, hid, g.label, note)]; %#ok<AGROW>
        html = [html unc_bullets(keys, limits, tables, variants) '</div>']; %#ok<AGROW>
    end
    html = [html '</section>'];
end

function html = unc_bullets(keys, limits, tables, variants)
    trios = zeros(numel(keys), 3);
    for i = 1:numel(keys)
        vals = metric_values(tables, keys{i});
        trios(i, :) = vals(pair_trio(variants, metric_pair(keys{i})));
    end
    gmax = max(trios(isfinite(trios)));
    html = '<div class="bullet-rows">';
    for i = 1:numel(keys)
        info = limits.(keys{i}); t = trios(i, :);
        fin = t(isfinite(t));
        if isempty(fin) || ~isfinite(t(2))
            track = '<span class="bullet-track none"></span>'; val = '&mdash;'; note = 'no data';
        else
            if isfinite(info.limit)
                scale = max([info.limit, fin]);
                tick = sprintf('<span class="bullet-level" style="left:%.1f%%"></span>', 100 * info.limit / scale);
                note = sprintf('ITRUSST level %.3g %s (not applied)', info.limit, html_utils.escape(info.unit));
            else
                scale = gmax; tick = ''; note = '';
            end
            if ~(scale > 0); scale = 1; end
            l = 100 * min(fin) / scale; w = max(0.5, 100 * (max(fin) - min(fin)) / scale);
            track = sprintf(['<span class="bullet-track"><span class="bullet-fill" style="left:%.1f%%;width:%.1f%%"></span>' ...
                '<span class="bullet-default" style="left:%.1f%%"></span>%s</span>'], l, w, 100 * t(2) / scale, tick);
            if numel(fin) > 1
                val = sprintf('%.3g <span class="u">(%.3g&ndash;%.3g) %s</span>', t(2), min(fin), max(fin), html_utils.escape(info.unit));
            else
                val = sprintf('%.3g <span class="u">%s</span>', t(2), html_utils.escape(info.unit));
            end
        end
        if fov_unreliable(variants, keys{i}) && isfinite(t(2))
            note = strjoin([{note}, {'bounds not reliable in the partial FOV'}], '; ');
            if startsWith(note, '; '); note = note(3:end); end
        end
        html = [html sprintf(['<div class="bullet-row"><span class="bullet-label">%s</span>%s' ...
            '<span class="bullet-value">%s</span><span class="bullet-note">%s</span></div>'], ...
            risk_label_html(info.label), track, val, note)]; %#ok<AGROW>
    end
    html = [html '</div>'];
end

function html = build_acoustic_section(tables, variants, variant_affixes, parameters, subject_id, medium, is_layered)
    html = '';

    % Summary range table
    if is_layered
        key_metrics = {'Isppa', 'Isppa_brain', 'Isppa_skull', 'Isppa_skin', ...
                       'real_focal_distance_bowl_mm', 'MI_brain', 'MI_tc', ...
                       'Ipa_target', 'halfmax_ISPPA_volume_brain_mm3'};
    else
        key_metrics = {'Isppa', 'Isppa_after_exitplane', 'Psptp', 'Ptp_target', ...
                       'real_focal_distance_bowl_mm', 'Ipa_target'};
    end

    html = [html '<h3>Key Acoustic Metrics</h3>'];
    html = [html build_range_table(tables, variants, key_metrics)];

    % Intensity images — y-slice only (3 columns: Trans-H | Default | Trans-L)
    trio = pair_trio(variants, 'trans');
    html = [html sprintf('<h3 style="margin-top:24px;">Intensity Maps (%s | %s | %s)</h3>', variants(trio).label)];
    html = [html '<div class="image-grid image-grid--3col">'];
    any_intensity = false;
    for v = trio
        aff = variant_affixes{v};
        lbl = variants(v).label;
        img_path = fullfile(parameters.io.dir_img, ...
            sprintf('sub-%03d_%s_intensity_y%s.png', subject_id, medium, aff));
        img_html = html_utils.embed_image(img_path, lbl, lbl);
        if ~isempty(img_html)
            html = [html img_html];
            any_intensity = true;
        else
            html = [html sprintf('<figure><div class="placeholder-img">%s<br>Image not found</div></figure>', html_utils.escape(lbl))];
        end
    end
    if ~any_intensity
        % strip the heading if no images at all
        html = regexprep(html, '<h3[^>]*>Intensity Maps[^<]*</h3>', '');
    end
    html = [html '</div>'];
end

function html = build_thermal_section(tables, heating, variants, variant_affixes, parameters, subject_id, medium)
    html = '';

    key_metrics = {'maxT', 'maxT_brain', 'maxT_skull', 'maxT_skin', ...
                   'riseT_brain', 'riseT_skull', 'riseT_skin', ...
                   'CEM43_brain', 'CEM43_skull', 'CEM43_skin'};

    html = [html '<h3>Thermal Metrics</h3>'];
    html = [html build_range_table(tables, variants, key_metrics)];

    % Temperature vs. Time images (thermal_max, Temp-H | Default | Temp-L)
    trio = pair_trio(variants, 'temp');
    html = [html sprintf('<h3 style="margin-top:24px;">Temperature vs. Time (%s | %s | %s)</h3>', variants(trio).label)];
    html = [html '<div class="image-grid image-grid--3col">'];
    any_thermal_max = false;
    for v = trio
        aff = variant_affixes{v};
        lbl = variants(v).label;
        img_path = fullfile(parameters.io.dir_img, ...
            sprintf('sub-%03d_%s_thermal_max%s.png', subject_id, medium, aff));
        img_html = html_utils.embed_image(img_path, lbl, lbl);
        if ~isempty(img_html)
            html = [html img_html];
            any_thermal_max = true;
        else
            html = [html sprintf('<figure><div class="placeholder-img">%s<br>Image not found</div></figure>', html_utils.escape(lbl))];
        end
    end
    if ~any_thermal_max
        html = regexprep(html, '<h3[^>]*>Temperature vs\. Time[^<]*</h3>', '');
    end
    html = [html '</div>'];

    % Uncertainty band timeseries plots (separate plots, generated from .mat data)
    % over the Temp pair, in [high, default, low] order.
    heating = heating(trio);
    has_ts = any(~cellfun(@isempty, heating));
    if has_ts
        caption = ['<p style="font-size:0.85em;color:#64748b;margin:4px 0 12px;">' ...
            'Shaded area: Temp-H&#8211;Temp-L range. ' ...
            'Solid line: default variant. Dashed lines: Temp-H (red) / Temp-L (gray).</p>'];

        html = [html '<h3 style="margin-top:28px;">Temperature Timeseries — Global Maximum (Uncertainty)</h3>'];
        html = [html caption];
        html = [html fov_ts_svg(heating, variants, {'maxT'}, 'T', 37, 'Temp (&#176;C)', false)];

        html = [html '<h3 style="margin-top:20px;">CEM43 Timeseries — Global Maximum (Uncertainty)</h3>'];
        html = [html caption];
        html = [html fov_ts_svg(heating, variants, {'CEM43_brain', 'CEM43_skull', 'CEM43_skin'}, ...
            'CEM43', 0, 'CEM43 (min)', false)];

        % Per-layer plots when layered data is present
        layer_names = get_ts_layer_names(heating, 'T');
        if ~isempty(layer_names)
            html = [html '<h3 style="margin-top:20px;">Per-Layer Temperature Timeseries (Uncertainty)</h3>'];
            html = [html caption];
            for li = 1:numel(layer_names)
                lname = layer_names{li};
                html = [html sprintf('<h4 style="margin:12px 0 4px;color:#475569;">%s</h4>', ...
                    html_utils.escape(strrep(lname, '_', ' ')))];
                html = [html fov_ts_svg(heating, variants, {['maxT_' lname]}, 'T', 37, 'Temp (&#176;C)', lname)];
            end

            layer_names_cem = get_ts_layer_names(heating, 'CEM43');
            if ~isempty(layer_names_cem)
                html = [html '<h3 style="margin-top:20px;">Per-Layer CEM43 Timeseries (Uncertainty)</h3>'];
                html = [html caption];
                for li = 1:numel(layer_names_cem)
                    lname = layer_names_cem{li};
                    html = [html sprintf('<h4 style="margin:12px 0 4px;color:#475569;">%s</h4>', ...
                        html_utils.escape(strrep(lname, '_', ' ')))];
                    html = [html fov_ts_svg(heating, variants, {['CEM43_' lname]}, 'CEM43', 0, 'CEM43 (min)', lname)];
                end
            end
        end
    end
end

function layer_names = get_ts_layer_names(heating, metric)
% Return layer names found in heating{v}.timeseries.<metric> for any variant v.
    layer_names = {};
    for v = 1:numel(heating)
        if ~isempty(heating{v}) && isfield(heating{v}, 'timeseries') && ...
                isstruct(heating{v}.timeseries) && isfield(heating{v}.timeseries, metric)
            layer_names = fieldnames(heating{v}.timeseries.(metric));
            return
        end
    end
end

function html = build_images_section(variants, variant_affixes, parameters, subject_id, medium, is_layered)
% Thermal maps of the Temp pair and the default (the Trans variants run no heating).
    html = '';
    trio = pair_trio(variants, 'temp');

    image_specs = {};
    if is_layered
        % Affix goes after the metric, matching thermal_analysis/thermal_plot_sim naming
        image_specs{end+1} = {fullfile(parameters.io.dir_img,  sprintf('sub-%03d_%s_maxT_y%%s.png',  subject_id, medium)), 'Max Temperature (y-slice)'};
        image_specs{end+1} = {fullfile(parameters.io.dir_img,  sprintf('sub-%03d_%s_thermal%%s.png', subject_id, medium)), 'Temperature vs. Time'};
        image_specs{end+1} = {fullfile(parameters.io.dir_img,  sprintf('sub-%03d_%s_CEM%%s.png',     subject_id, medium)), 'CEM43 vs. Time'};
    end

    for k = 1:numel(image_specs)
        pattern = image_specs{k}{1};
        title   = image_specs{k}{2};
        html = [html sprintf('<h3>%s</h3>', html_utils.escape(title))];
        html = [html '<div class="image-grid image-grid--3col">'];
        any_found = false;
        for v = trio
            aff = variant_affixes{v};
            lbl = variants(v).label;
            img_path = sprintf(pattern, aff);
            img_html = html_utils.embed_image(img_path, lbl, lbl);
            if ~isempty(img_html)
                html = [html img_html];
                any_found = true;
            else
                html = [html sprintf('<figure><div class="placeholder-img">%s<br>Not found</div></figure>', html_utils.escape(lbl))];
            end
        end
        if ~any_found
            html = strrep(html, sprintf('<h3>%s</h3>', html_utils.escape(title)), '');
        end
        html = [html '</div>'];
    end
end

function html = build_tables_section(tables, variant_labels, is_layered)
    html = '';
    for v = 1:numel(tables)
        if isempty(tables{v})
            html = [html sprintf('<h3>%s</h3><p class="placeholder">Table not found.</p>', ...
                html_utils.escape(variant_labels{v}))];
            continue;
        end
        html = [html sprintf('<h3>%s</h3>', html_utils.escape(variant_labels{v}))];
        html = [html table2html(tables{v})];
    end
end

%% ========================================================================
%  RANGE TABLE
%% ========================================================================

function html = build_range_table(tables, variants, metric_names)
% Build a table with one row per metric, columns: metric | one per variant |
% range over the metric's pair (Trans for acoustic, Temp for thermal) | limit
    limits = struct();
    if is_layered_limits(metric_names)
        limits = get_risk_limits(true);
    end

    html = '<div class="table-wrapper"><table class="data-table"><thead><tr>';
    html = [html '<th>Metric</th>'];
    for v = 1:numel(variants)
        html = [html sprintf('<th>%s</th>', html_utils.escape(variants(v).label))];
    end
    html = [html '<th>Range</th><th>Limit</th></tr></thead><tbody>'];

    for m = 1:numel(metric_names)
        name = metric_names{m};

        vals = metric_values(tables, name);
        trio = pair_trio(variants, metric_pair(name));

        % Limit, and colour from the highest value of default and pair
        limit_val = Inf;
        limit_str = '—';
        if isfield(limits, name)
            limit_val = limits.(name).limit;
            if ~isinf(limit_val)
                limit_str = sprintf('%.3g %s', limit_val, limits.(name).unit);
            else
                limit_str = sprintf('inf %s', limits.(name).unit);
            end
        end
        worst = max(vals(trio), [], 'omitnan');
        floor_val = 0;
        if isfield(limits, name); floor_val = risk_floor(limits.(name)); end
        row_color = risk_color(worst, limit_val, floor_val);

        html = [html sprintf('<tr class="row-%s">', row_color)];
        html = [html sprintf('<td><strong>%s</strong></td>', html_utils.escape(name))];
        unrel = fov_unreliable(variants, name);
        for v = 1:numel(vals)
            if unrel && ~strcmp(variants(v).name, 'default')
                html = [html '<td title="not reliable in the partial FOV">n/r</td>'];
            elseif isnan(vals(v))
                html = [html '<td>N/A</td>'];
            else
                html = [html sprintf('<td>%.4g</td>', vals(v))];
            end
        end

        % Range column: default and the metric's pair
        valid = vals(trio);
        valid = valid(~isnan(valid));
        if unrel
            html = [html '<td>bounds not reliable in the partial FOV</td>'];
        elseif numel(valid) >= 2
            html = [html sprintf('<td>%.3g &ndash; %.3g</td>', min(valid), max(valid))];
        elseif numel(valid) == 1
            html = [html sprintf('<td>%.3g</td>', valid)];
        else
            html = [html '<td>N/A</td>'];
        end

        html = [html sprintf('<td>%s</td>', html_utils.escape(limit_str))];
        html = [html '</tr>'];
    end

    html = [html '</tbody></table></div>'];
end

function tf = is_layered_limits(metric_names)
% Heuristic: if any metric is tissue-specific, use layered limits.
    layered_keys = {'MI_brain', 'MI_skull', 'MI_skin', 'MI_tc', ...
                    'riseT_brain', 'CEM43_brain', 'maxT_brain', ...
                    'Isppa_brain', 'Isppa_skull', 'Isppa_skin'};
    tf = any(ismember(metric_names, layered_keys));
end

%% ========================================================================
%  PSEUDO-CT SKULL VS. BOUNDS
%% ========================================================================

function html = build_pct_bounds_section(parameters, variants, default_affix)
% Histograms of the default variant's pseudo-CT skull properties (the
% medium_stats cache of MEDIUM_SETUP, else PCT_PREDICT_SKULL_PROPERTIES) with
% the band of the bound variants' homogeneous skull values.
    stats_file = fullfile(parameters.io.dir_output, 'cache', sprintf('sub-%03d_%s_medium_stats%s.json', ...
        parameters.subject_id, parameters.simulation.medium, default_affix));
    if isfile(stats_file)
        stats = jsondecode(fileread(stats_file));
        origin = sprintf('mapped skull of the default run (%s)', html_utils.escape(stats_file));
    else
        stats = pct_predict_skull_properties(parameters, write=false);
        origin = sprintf('predicted from the pseudo-CT (%s voxels), no medium_stats cache found', stats.source);
    end

    bounds = struct();
    for v = variants(~strcmp({variants.name}, 'default'))
        if isfield(parameters, 'uncertainty') && isfield(parameters.uncertainty, 'bound_skull') && ...
                isfield(parameters.uncertainty.bound_skull, v.name)
            bounds.(v.name) = parameters.uncertainty.bound_skull.(v.name);
            continue
        end
        try
            bounds.(v.name) = uncertainty_medium_layer(parameters, v.name).medium_properties.skull;
        catch ME
            % The report is still written without this input; the reason is shown.
            warn('PRESTUS:report:inputUnreadable', 'Report: %s not read: %s', 'variant skull bounds', ME.message);
        end
    end

    props = {'density', 'Density [kg/m&#179;]'; 'sound_speed', 'Sound speed [m/s]'; ...
             'alpha_coeff', 'Attenuation [dB/(cm&#183;MHz^y)]'};
    html = ['<p style="font-size:0.85em;color:#64748b;margin:0 0 12px;">The default variant maps the skull ' ...
        'from the pseudo-CT; the bound variants give the same skull voxels the homogeneous values of their ' ...
        'bounds. Histogram: ' origin '. Shaded band: range of the bound variants'' skull values. ' ...
        sprintf('Mapping: density %s, sound speed %s, attenuation %s.</p>', ...
        html_utils.escape(char(stats.mapping.density)), html_utils.escape(char(stats.mapping.sound_speed)), ...
        html_utils.escape(char(stats.mapping.attenuation)))];
    html = [html '<div class="image-grid image-grid--3col">'];
    for k = 1:size(props, 1)
        key = props{k, 1};
        vals = cellfun(@(n) bounds.(n).(key), fieldnames(bounds));
        if isfield(stats.properties, key)
            html = [html '<figure>' pct_histogram_svg(stats.properties.(key), vals, props{k, 2}) '</figure>']; %#ok<AGROW>
        end
    end
    html = [html '</div>'];
end

function svg = pct_histogram_svg(dist, band_vals, x_label)
% Inline SVG histogram with a shaded band [min, max] of band_vals and the
% share of voxels in bins whose centre lies outside it.
    W = 320; H = 200; pl = 10; pr = 10; pt = 22; pb = 34;
    counts = double(dist.histogram.counts(:)');
    edges  = double(dist.histogram.edges(:)');
    lo = min(band_vals); hi = max(band_vals);
    x0 = min([edges(1), lo]); x1 = max([edges(end), hi]);
    if x1 <= x0; x1 = x0 + 1; end
    pad = 0.04 * (x1 - x0); x0 = x0 - pad; x1 = x1 + pad;
    sx = @(x) pl + (x - x0) / (x1 - x0) * (W - pl - pr);
    cmax = max([counts, 1]);
    sy = @(c) H - pb - c / cmax * (H - pt - pb);
    svg = sprintf(['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" ' ...
        'style="width:100%%;height:auto;background:white;border-radius:4px;">'], W, H);
    if ~isempty(band_vals)
        svg = [svg sprintf('<rect x="%.1f" y="%d" width="%.1f" height="%d" fill="#d98a1f" fill-opacity="0.22"/>', ...
            sx(lo), pt, max(sx(hi) - sx(lo), 1.5), H - pt - pb)];
    end
    for i = 1:numel(counts)
        svg = [svg sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#8d9db6"/>', ...
            sx(edges(i)), sy(counts(i)), max(sx(edges(i+1)) - sx(edges(i)), 0.5), H - pb - sy(counts(i)))]; %#ok<AGROW>
    end
    svg = [svg sprintf('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#cbd5e1"/>', pl, H - pb, W - pr, H - pb)];
    for t = [x0 + pad, (x0 + x1) / 2, x1 - pad]
        svg = [svg sprintf('<text x="%.1f" y="%d" text-anchor="middle" font-size="9" fill="#64748b">%.3g</text>', ...
            sx(t), H - pb + 12, t)]; %#ok<AGROW>
    end
    svg = [svg sprintf('<text x="%d" y="%d" text-anchor="middle" font-size="10" fill="#475569">%s</text>', ...
        W / 2, H - 4, x_label)];
    if sum(counts) > 0 && ~isempty(band_vals)
        centres = (edges(1:end-1) + edges(2:end)) / 2;
        outside = sum(counts(centres < lo | centres > hi)) / sum(counts);
        svg = [svg sprintf('<text x="%d" y="%d" text-anchor="end" font-size="10" fill="#1e293b">%.0f%% outside</text>', ...
            W - pr, 14, 100 * outside)];
    end
    svg = [svg '</svg>'];
end

%% ========================================================================
%  UNCERTAINTY TIMESERIES SVG PLOT
%% ========================================================================

function html = fov_ts_svg(heating, variants, endpoints, metric, y_floor, y_label, layer)
% BUILD_METRIC_UNCERTAINTY_SVG over the Temp trio [high, default, low], with
% the bound traces left out when any endpoint metric of the plot is not
% reliable in the partial FOV (ASSESS_FOV_VARIANTS).
    if any(cellfun(@(e) fov_unreliable(variants, e), endpoints))
        heating([1 3]) = {[]};
        html = [build_metric_uncertainty_svg(heating, metric, y_floor, y_label, layer) ...
            '<p class="crit-note">Temp-H/L traces not shown: not reliable in the partial FOV.</p>'];
    else
        html = build_metric_uncertainty_svg(heating, metric, y_floor, y_label, layer);
    end
end

function html = build_metric_uncertainty_svg(heating, metric, y_floor, y_label, layer)
% Build an inline SVG showing a timeseries metric with uncertainty band across
% three variants (high=1, default=2, low=3; the Temp pair).
%
% metric  - field name in heating{v}.timeseries, e.g. 'T' or 'CEM43'
% y_floor - lower y-axis bound (37 for temperature, 0 for CEM43)
% y_label - y-axis label string (may include HTML entities)
% layer   - char layer name to plot (e.g. 'brain'), or false for global max

    html = '';
    ts_data = cell(1, 3);
    n_pts = 0;
    y_max_all = y_floor;

    for v = 1:3
        ts_line = [];
        if ~isempty(heating{v}) && isfield(heating{v}, 'timeseries')
            ts = heating{v}.timeseries;
            if isstruct(ts) && isfield(ts, metric)
                m = ts.(metric);
                if ischar(layer) || isstring(layer)
                    % Single named layer
                    if isfield(m, layer)
                        ts_line = m.(layer)(:);
                    end
                else
                    % Global maximum across all layers (layer == false)
                    if isstruct(m)
                        fns = fieldnames(m);
                        for li = 1:numel(fns)
                            ldata = m.(fns{li})(:);
                            if isempty(ts_line)
                                ts_line = ldata;
                            else
                                n_c = min(numel(ts_line), numel(ldata));
                                ts_line(1:n_c) = max(ts_line(1:n_c), ldata(1:n_c));
                            end
                        end
                    elseif isnumeric(m)
                        ts_line = max(m, [], 2);
                    end
                end
            end
        end
        if ~isempty(ts_line)
            finite_vals = ts_line(isfinite(ts_line));
            if ~isempty(finite_vals)
                y_max_all = max(y_max_all, max(finite_vals));
            end
            ts_data{v} = ts_line;
            n_pts = max(n_pts, numel(ts_line));
        end
    end

    if n_pts == 0
        html = '<p class="placeholder">No timeseries data available.</p>';
        return;
    end

    for v = 1:3
        if isempty(ts_data{v})
            ts_data{v} = NaN(n_pts, 1);
        elseif numel(ts_data{v}) < n_pts
            ts_data{v}(end+1:n_pts) = NaN;
        end
    end

    W = 700; H = 300;
    pad_l = 62; pad_r = 20; pad_t = 20; pad_b = 50;
    plot_w = W - pad_l - pad_r;
    plot_h = H - pad_t - pad_b;

    y_min   = y_floor;
    y_range = max(y_max_all * 1.05, y_min + 0.01) - y_min;
    x_scale = plot_w / max(n_pts - 1, 1);
    y_scale = plot_h / y_range;

    % Band polygon: high (index 1) forward then low (index 3) backward
    band_pts = '';
    for i = 1:n_pts
        x   = pad_l + (i-1) * x_scale;
        val = ts_data{1}(i);
        if isnan(val); val = y_min; end
        y   = pad_t + plot_h - (val - y_min) * y_scale;
        band_pts = [band_pts sprintf('%.1f,%.1f ', x, y)];
    end
    for i = n_pts:-1:1
        x   = pad_l + (i-1) * x_scale;
        val = ts_data{3}(i);
        if isnan(val); val = y_min; end
        y   = pad_t + plot_h - (val - y_min) * y_scale;
        band_pts = [band_pts sprintf('%.1f,%.1f ', x, y)];
    end

    % Helper: build polyline point string for one variant
    function pts = variant_pts(v_idx)
        pts = '';
        for ii = 1:n_pts
            xx  = pad_l + (ii-1) * x_scale;
            vv  = ts_data{v_idx}(ii);
            if isnan(vv); continue; end
            yy  = pad_t + plot_h - (vv - y_min) * y_scale;
            pts = [pts sprintf('%.1f,%.1f ', xx, yy)];
        end
    end

    % Y-axis ticks
    n_ticks  = 5;
    tick_svg = '';
    for k = 0:n_ticks
        val = y_min + y_range * k / n_ticks;
        yp  = pad_t + plot_h - (val - y_min) * y_scale;
        tick_svg = [tick_svg ...
            sprintf('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#e2e8f0" stroke-width="1"/>', ...
                pad_l, yp, W-pad_r, yp) ...
            sprintf('<text x="%d" y="%.1f" text-anchor="end" font-size="10" fill="#94a3b8">%.3g</text>', ...
                pad_l-4, yp+4, val)];
    end

    % X-axis ticks
    xtick_svg = '';
    for k = 0:4
        idx = round(k * (n_pts-1) / 4) + 1;
        xp  = pad_l + (idx-1) * x_scale;
        xtick_svg = [xtick_svg ...
            sprintf('<text x="%.1f" y="%d" text-anchor="middle" font-size="10" fill="#94a3b8">%d</text>', ...
                xp, H-pad_b+14, idx)];
    end

    svg = ['<svg class="chart" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' num2str(W) ' ' num2str(H) '" ' ...
           'style="width:100%;max-width:' num2str(W) 'px;height:auto;display:block;margin:0 auto 12px;">'];
    svg = [svg sprintf('<rect width="%d" height="%d" fill="white" rx="4" ry="4"/>', W, H)];
    svg = [svg tick_svg xtick_svg];
    svg = [svg sprintf('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#cbd5e1" stroke-width="1.5"/>', ...
        pad_l, pad_t, pad_l, pad_t+plot_h)];
    svg = [svg sprintf('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#cbd5e1" stroke-width="1.5"/>', ...
        pad_l, pad_t+plot_h, pad_l+plot_w, pad_t+plot_h)];
    svg = [svg sprintf('<text x="%.1f" y="%d" text-anchor="middle" font-size="11" fill="#64748b">Time step</text>', ...
        pad_l + plot_w/2, H-4)];
    svg = [svg sprintf('<text x="%d" y="%.1f" text-anchor="middle" font-size="11" fill="#64748b" ', ...
        12, pad_t + plot_h/2) ...
        'transform="rotate(-90,' num2str(12) ',' num2str(pad_t+plot_h/2) ')">' y_label '</text>'];

    % Uncertainty band
    if ~isempty(strtrim(band_pts))
        svg = [svg sprintf('<polygon points="%s" fill="#3b82f6" fill-opacity="0.15" stroke="none"/>', band_pts)];
    end
    % High (dashed red)
    lib_pts = variant_pts(1);
    if ~isempty(strtrim(lib_pts))
        svg = [svg sprintf('<polyline points="%s" fill="none" stroke="#ef4444" stroke-width="1.5" stroke-dasharray="4,3"/>', lib_pts)];
    end
    % Low (dashed gray)
    cons_pts = variant_pts(3);
    if ~isempty(strtrim(cons_pts))
        svg = [svg sprintf('<polyline points="%s" fill="none" stroke="#94a3b8" stroke-width="1.5" stroke-dasharray="4,3"/>', cons_pts)];
    end
    % Default (solid blue, drawn last so it sits on top)
    def_pts = variant_pts(2);
    if ~isempty(strtrim(def_pts))
        svg = [svg sprintf('<polyline points="%s" fill="none" stroke="#1d4ed8" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>', ...
            def_pts)];
    end

    % Legend
    lx = pad_l + plot_w - 150; ly = pad_t + 10;
    svg = [svg sprintf('<rect x="%d" y="%d" width="150" height="64" rx="3" fill="white" fill-opacity="0.85" stroke="#e2e8f0"/>', lx, ly)];
    svg = [svg sprintf('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#1d4ed8" stroke-width="2"/><text x="%d" y="%d" font-size="10" fill="#475569">Default</text>', ...
        lx+6, ly+16, lx+26, ly+16, lx+30, ly+20)];
    svg = [svg sprintf('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#ef4444" stroke-width="1.5" stroke-dasharray="4,3"/><text x="%d" y="%d" font-size="10" fill="#475569">Temp-H</text>', ...
        lx+6, ly+32, lx+26, ly+32, lx+30, ly+36)];
    svg = [svg sprintf('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#94a3b8" stroke-width="1.5" stroke-dasharray="4,3"/><text x="%d" y="%d" font-size="10" fill="#475569">Temp-L</text>', ...
        lx+6, ly+48, lx+26, ly+48, lx+30, ly+52)];
    svg = [svg '</svg>'];

    html = svg;
end

%% ========================================================================
%  PIPELINE TIMING
%% ========================================================================

function timing = parse_timing_from_log(log_path)
% Parse a diary log file and return a struct array with fields:
%   label (char), seconds (double).
% Returns empty struct array if the file is missing or parsing fails.
    timing = struct('label', {}, 'seconds', {});
    if isempty(log_path) || ~isfile(log_path); return; end
    try
        fid = fopen(log_path, 'r', 'n', 'UTF-8');
        if fid == -1; return; end
        lines = {};
        while ~feof(fid)
            lines{end+1} = fgetl(fid); %#ok<AGROW>
        end
        fclose(fid);
    catch ME
        % The report is still written without this input; the reason is shown.
        warn('PRESTUS:report:inputUnreadable', 'Report: %s not read: %s', 'run log', ME.message);
        return;
    end
    % Match timer-stop lines: ⏱ <label>  <seconds>s | ...
    % The ⏱ character is U+23F1 (UTF-8: E2 8F B1).
    timer_char = native2unicode([0xE2, 0x8F, 0xB1], 'UTF-8');
    pat = ['^' timer_char '\s+(\S+)\s+([\d.]+)s\b'];
    for li = 1:numel(lines)
        ln = lines{li};
        if ~ischar(ln) || isempty(ln); continue; end
        tok = regexp(ln, pat, 'tokens');
        if ~isempty(tok)
            t.label   = tok{1}{1};
            t.seconds = str2double(tok{1}{2});
            timing(end+1) = t; %#ok<AGROW>
        end
    end
end

function html = build_timing_section(parameters, variants)
% Build an HTML table showing per-step wall times across all pipeline
% stages, using the pre-assigned log file paths in
% parameters.uncertainty.log_files.
% Returns empty string if no timing data is found.

    if ~isfield(parameters, 'uncertainty') || ~isfield(parameters.uncertainty, 'log_files')
        html = '';
        return;
    end
    lf = parameters.uncertainty.log_files;  % struct: stage1, report and one field per variant name

    % Stage 1: preprocessing steps (preproc, medium, source)
    t_stage1 = parse_timing_from_log(char(lf.stage1));

    % Stages 2–6: simulation variants (acoustic, thermal, total pipeline)
    t_variants = cell(1, numel(variants));
    for v = 1:numel(variants)
        if isfield(lf, variants(v).name)
            t_variants{v} = parse_timing_from_log(char(lf.(variants(v).name)));
        end
    end

    % Stage 7: report
    t_report = parse_timing_from_log(char(lf.report));

    any_data = ~isempty(t_stage1) || any(~cellfun(@isempty, t_variants)) || ~isempty(t_report);
    if ~any_data
        html = '';
        return;
    end

    % Step definitions: {log_label, display_label, source}
    % source: 'stage1' | 'variant' | 'report' | 'total'
    % 'total' spans all variant columns and the report column.
    steps = { ...
        'preproc',           'Head preprocessing',  'stage1';  ...
        'medium',            'Medium setup',         'stage1';  ...
        'source',            'Source setup',         'stage1';  ...
        'acoustic',          'Acoustic simulation',  'variant'; ...
        'acoustic_analysis', 'Acoustic analysis',    'variant'; ...
        'thermal',           'Thermal simulation',   'variant'; ...
        'thermal_analysis',  'Thermal analysis',     'variant'; ...
        'nifti',             'NIfTI export',         'variant'; ...
        'prestus_pipeline',  'Total (pipeline)',     'total';   ...
    };

    % Column headers: Stage 1 | one per variant | Report
    col_labels = [{'Stage 1'}, {variants.label}, {'Report'}];
    pair_colors = struct('temp', '#b91c1c', 'trans', '#1d4ed8');
    col_colors = cell(1, numel(variants));
    for v = 1:numel(variants)
        if isempty(variants(v).pair)
            col_colors{v} = '#1e293b';
        else
            col_colors{v} = pair_colors.(variants(v).pair);
        end
    end
    col_colors = [{'#475569'}, col_colors, {'#475569'}];

    html = '<p style="font-size:0.82em;color:#64748b;margin:0 0 12px;">Wall times from pre-assigned log files for each pipeline stage. Steps skipped due to caching are shown as —.</p>';
    html = [html '<div style="overflow-x:auto"><table class="range-table" style="min-width:600px">'];
    html = [html '<thead><tr><th>Step</th>'];
    for c = 1:numel(col_labels)
        html = [html sprintf('<th style="color:%s">%s</th>', col_colors{c}, col_labels{c})]; %#ok<AGROW>
    end
    html = [html '</tr></thead><tbody>'];

    function s = lookup(t, key)
        s = NaN;
        for ti = 1:numel(t)
            if strcmp(t(ti).label, key); s = t(ti).seconds; return; end
        end
    end

    function str = fmt(s)
        if isnan(s); str = ''; return; end
        if s >= 3600;     str = sprintf('%.1f h',   s / 3600);
        elseif s >= 60;   str = sprintf('%.1f min', s / 60);
        else;             str = sprintf('%.0f s',   s);
        end
    end

    function str = cell_html(s)
        if isnan(s)
            str = '<td style="color:#94a3b8">—</td>';
        else
            str = sprintf('<td>%s</td>', fmt(s));
        end
    end

    for si = 1:size(steps, 1)
        key    = steps{si, 1};
        lbl    = steps{si, 2};
        src    = steps{si, 3};
        is_tot = strcmp(key, 'prestus_pipeline');
        row_style = '';
        if is_tot; row_style = ' style="font-weight:600;border-top:2px solid #e2e8f0"'; end

        html = [html sprintf('<tr%s><td>%s</td>', row_style, lbl)]; %#ok<AGROW>

        % Stage 1 column
        if strcmp(src, 'stage1')
            html = [html cell_html(lookup(t_stage1, key))]; %#ok<AGROW>
        elseif strcmp(src, 'total')
            html = [html '<td style="color:#94a3b8">—</td>']; %#ok<AGROW>
        else
            html = [html '<td style="color:#e2e8f0">·</td>']; %#ok<AGROW>
        end

        % Variant columns
        for v = 1:numel(variants)
            if strcmp(src, 'variant') || strcmp(src, 'total')
                html = [html cell_html(lookup(t_variants{v}, key))]; %#ok<AGROW>
            else
                html = [html '<td style="color:#e2e8f0">·</td>']; %#ok<AGROW>
            end
        end

        % Report column
        if strcmp(src, 'report') || strcmp(src, 'total')
            html = [html cell_html(lookup(t_report, key))]; %#ok<AGROW>
        else
            html = [html '<td style="color:#e2e8f0">·</td>']; %#ok<AGROW>
        end

        html = [html '</tr>']; %#ok<AGROW>
    end

    html = [html '</tbody></table></div>'];
end

%% ========================================================================
%  UTILITIES
%% ========================================================================

function html = build_toc(is_layered, has_thermal, has_fov)
    html = '<nav class="toc" id="toc">';
    html = [html '<strong style="font-size:0.85em;color:#475569;">Uncertainty</strong>'];
    html = [html '<a href="#header">Header</a>'];
    html = [html '<a href="#safety">NSR Assessment</a>'];
    html = [html '<a href="#other">Other</a>'];
    if has_fov
        html = [html '<a href="#fov">Partial FOV</a>'];
    end
    html = [html '<a href="#acoustic">Acoustic</a>'];
    if has_thermal && is_layered
        html = [html '<a href="#thermal">Thermal</a>'];
    end
    html = [html '<a href="#images">Images</a>'];
    html = [html '<a href="#methods">Methods</a>'];
    html = [html '<a href="#timing">Timing</a>'];
    html = [html '<a href="#tables">Tables</a>'];
    html = [html '</nav>'];
end

%% ========================================================================
%  CSS STYLES
%% ========================================================================

function css = css_styles()
% Uncertainty-report CSS: base rules plus uncertainty-specific additions.
css = [css_styles_base() ...
newline ...
'/* Uncertainty-specific: positioned safety bars with markers */' newline ...
'.safety-bar-range { font-size: 0.72em; color: #64748b; margin-top: 6px; margin-bottom: 2px; }' newline ...
'.safety-bar-track { position: relative; height: 4px; background: #e2e8f0; border-radius: 2px; overflow: visible; }' newline ...
'.safety-bar { height: 100%; border-radius: 2px; position: absolute; z-index: 1; }' newline ...
'.safety-bar-limit { position: absolute; top: -3px; width: 2px; height: 10px; background: #94a3b8; border-radius: 0; transform: translateX(-50%); z-index: 1; border-left: 1px dashed #64748b; }' newline ...
'.safety-green .safety-bar { background: var(--green); }' newline ...
'.safety-amber .safety-bar { background: var(--amber); }' newline ...
'.safety-red   .safety-bar { background: var(--red); }' newline ...
newline ...
'/* Uncertainty-specific: range table */' newline ...
'.range-table { width: 100%; border-collapse: collapse; font-size: 0.9em; }' newline ...
'.range-table th, .range-table td { padding: 8px 12px; text-align: left; border-bottom: 1px solid #e2e8f0; }' newline ...
'.range-table thead { background: #f1f5f9; }' newline ...
];
end
