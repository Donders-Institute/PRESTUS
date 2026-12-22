function crit = nsr_criteria(parameters, is_layered)
% NSR_CRITERIA  ITRUSST non-significant-risk criteria applied in the reports.
%
%   crit = nsr_criteria(parameters, is_layered)
%
% The ITRUSST consensus (Aubry et al., 2025, Table 1) lists alternatives: an
% exposure is mechanically non-significant risk if MI or MItc is at most 1.9,
% and thermally if any one of temperature rise, absolute temperature, thermal
% dose, or thermal index for the exposure time is within its level. The study
% chooses one criterion per category in the config; the report verdict uses
% only that one, and the other criteria are shown on request.
%
% Inputs:
%   parameters  PRESTUS parameter struct; reads report.nsr_mechanical,
%               report.nsr_thermal, report.nsr_uncertainty_basis, and
%               report.other_metrics
%   is_layered  true for head media, false for free water
%
% Output (struct):
%   crit.mechanical, crit.thermal  struct with fields
%       applied  key of the configured criterion
%       option   the configured criterion (one element of options)
%       options  struct array: key, label, rule, metrics (cell of metric names,
%                as in get_risk_limits)
%   crit.uncertainty_basis  'range' (default and bound variants) or 'default'
%   crit.other  struct with fields
%       groups   struct array: key, label, metrics
%       shown    cell of group keys shown when the report opens
%
% Free water has no intracranial tissue, so MItc is undefined there and the
% mechanical verdict uses MI (free water) whatever the config says.
%
% See also: GET_RISK_LIMITS, GENERATE_SIMULATION_REPORT

    deg = char(176);

    mech = struct('key', {'MI_tc', 'MI'}, ...
        'label', {'MI<sub>tc</sub>', 'MI (free water)'}, ...
        'rule', {['MI' '<sub>tc</sub> &le; 1.9, over intracranial tissue'], 'MI in free water &le; 1.9'}, ...
        'metrics', {{'MI_tc'}, {'MI'}});

    tissues = {'brain', 'skull', 'skin'};
    therm = struct('key', {'riseT', 'maxT', 'CEM43', 'TI'}, ...
        'label', {'Temperature rise', 'Absolute temperature', 'Thermal dose (CEM43)', ...
                  'Thermal index &times; exposure time'}, ...
        'rule', {['&le; 2 ' deg 'C above the tissue starting temperature'], ...
                 ['&le; 39 ' deg 'C assuming a 37 ' deg 'C baseline, shown as the rise above 37 ' deg 'C (&le; 2 ' deg 'C)'], ...
                 'brain 2, bone 16, skin 21 min', ...
                 'TIC within the ITRUSST level for this exposure time'}, ...
        'metrics', {strcat('riseT_', tissues), strcat('riseT37_', tissues), ...
                    strcat('CEM43_', tissues), {'TIC'}});

    crit = struct();
    crit.mechanical = struct('applied', pick(parameters, 'nsr_mechanical', {mech.key}, 'MI_tc'), ...
                             'options', {mech});
    if ~is_layered
        crit.mechanical.applied = 'MI';
    end
    crit.thermal = struct('applied', pick(parameters, 'nsr_thermal', {therm.key}, 'CEM43'), ...
                          'options', {therm});

    crit.mechanical.option = crit.mechanical.options(strcmp({mech.key}, crit.mechanical.applied));
    crit.thermal.option = crit.thermal.options(strcmp({therm.key}, crit.thermal.applied));
    % Uncertainty report: verdict from the whole investigated range or the default run only
    crit.uncertainty_basis = pick(parameters, 'nsr_uncertainty_basis', {'range', 'default'}, 'range');

    % Other exposure metrics: never part of the verdict
    other_mech = setdiff({mech.key}, {crit.mechanical.applied}, 'stable');
    if is_layered
        groups = struct('key', {'mechanical', 'intensity'}, ...
            'label', {'Mechanical index (other definitions)', 'Intensity (I<sub>SPPA</sub>)'}, ...
            'metrics', {[other_mech {'MI_brain'}], strcat('Isppa_', tissues)});
    else
        groups = struct('key', {'intensity'}, 'label', {'Intensity (I<sub>SPPA</sub>)'}, ...
            'metrics', {{'Isppa'}});   % MItc is undefined in free water
    end
    shown = {groups.key};
    % Every group key of any medium: a group that only this medium lacks (mechanical
    % in free water, the default config's first entry) is left out without a warning
    known = {'mechanical', 'intensity'};
    if isfield(parameters, 'report') && isfield(parameters.report, 'other_metrics')
        v = parameters.report.other_metrics;
        if ischar(v) || isstring(v); v = cellstr(v); end
        if iscell(v)
            v = cellfun(@char, v, 'UniformOutput', false);
            bad = setdiff(v, known);
            if ~isempty(bad)
                warn('PRESTUS:report:unknownOtherMetrics', ...
                    'report.other_metrics: unknown group(s) %s ignored; available: %s', ...
                    strjoin(bad, ', '), strjoin(known, ', '));
            end
            shown = intersect(v, {groups.key}, 'stable');
        end
    end
    crit.other = struct('groups', {groups}, 'shown', {shown});
end

function key = pick(parameters, field, allowed, default)
% Configured criterion key, or the default with a warning when unknown.
    key = default;
    if ~(isfield(parameters, 'report') && isfield(parameters.report, field))
        return
    end
    v = parameters.report.(field);
    if isstring(v); v = char(v); end
    if ~ischar(v) || isempty(v)
        return
    end
    hit = allowed(strcmpi(allowed, v));
    if isempty(hit)
        warn('PRESTUS:report:unknownNsrCriterion', ...
            'report.%s: unknown criterion "%s"; using "%s". Available: %s', ...
            field, v, default, strjoin(allowed, ', '));
    else
        key = hit{1};
    end
end
