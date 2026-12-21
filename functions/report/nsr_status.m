function [status, txt, over] = nsr_status(option, limits, getval)
% NSR_STATUS  Whether one ITRUSST criterion is met, with a short HTML text.
%
%   [status, txt, over] = nsr_status(option, limits, getval)
%
% Inputs:
%   option  one criterion from nsr_criteria (fields key, label, metrics)
%   limits  get_risk_limits output for the medium
%   getval  function handle: getval(metric_name) returns the value, NaN if absent
%
% Outputs:
%   status  'met' (all available values within the level), 'notmet' (any value
%           above), or 'na' (no value, or no level, e.g. TIC without TIC_limit)
%   txt     HTML, e.g. 'MI<sub>tc</sub> 0.256 &le; 1.9' or
%           'thermal dose (CEM43) within the level in brain, skull, and skin'
%   over    plain-text labels of the metrics above their level
%
% See also: NSR_CRITERIA, GET_RISK_LIMITS, RISK_LABEL_HTML
    keys = option.metrics(isfield(limits, option.metrics));
    vals = nan(1, numel(keys));
    lim = nan(1, numel(keys));
    for i = 1:numel(keys)
        v = getval(keys{i});
        if isnumeric(v) && isscalar(v); vals(i) = double(v); end
        lim(i) = limits.(keys{i}).limit;
    end
    ok = isfinite(vals) & isfinite(lim);
    over = {};
    if ~any(ok)
        status = 'na'; txt = sprintf('%s not evaluated (no data)', lower_first(option.label));
        return
    end
    is_over = ok & vals > lim;
    unit = @(i) html_utils.escape(limits.(keys{i}).unit);
    lab = @(i) risk_label_html(limits.(keys{i}).label);
    if any(is_over)
        status = 'notmet';
        idx = find(is_over);
        over = cellfun(@(k) limits.(k).label, keys(idx), 'UniformOutput', false);
        parts = arrayfun(@(i) strtrim(sprintf('%s %.3g &gt; %.3g %s', lab(i), vals(i), lim(i), unit(i))), ...
            idx, 'UniformOutput', false);
        txt = strjoin(parts, ', ');
    elseif numel(keys) == 1
        status = 'met';
        txt = strtrim(sprintf('%s %.3g &le; %.3g %s', lab(1), vals(1), lim(1), unit(1)));
    else
        status = 'met';
        tissues = regexprep(keys(ok), '^.*_', '');
        txt = sprintf('%s within the level in %s', lower_first(option.label), join_list(tissues));
    end
end

function s = join_list(c)
% 'a', 'a and b', 'a, b, and c' (serial comma)
    switch numel(c)
        case 1, s = c{1};
        case 2, s = [c{1} ' and ' c{2}];
        otherwise, s = [strjoin(c(1:end-1), ', ') ', and ' c{end}];
    end
end

function s = lower_first(s)
% Lower-case the first letter unless the word is an acronym (MI, TIC, CEM43).
    if numel(s) > 1 && ~isstrprop(s(2), 'upper'); s(1) = lower(s(1)); end
end
