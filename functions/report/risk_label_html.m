function s = risk_label_html(label)
% RISK_LABEL_HTML  NSR metric label as HTML: escaped, with subscripts for MItc and ISPPA.
%
%   s = risk_label_html(label)
%
% get_risk_limits keeps plain-text labels (CSV headers, logs, Nexus); the HTML
% reports pass them through here for the subscript.
%
% See also: GET_RISK_LIMITS, HTML_UTILS
    s = regexprep(html_utils.escape(char(label)), {'\<MItc\>', '\<ISPPA\>'}, {'MI<sub>tc</sub>', 'I<sub>SPPA</sub>'});
end
