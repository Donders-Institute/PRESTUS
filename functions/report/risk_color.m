function color = risk_color(value, limit, floor)
% RISK_COLOR  Return a colour string based on a value relative to an ITRUSST risk limit
%
% Returns 'green', 'amber', or 'red' based on value vs the ITRUSST
% non-significant risk limit: green < 50 %, amber 50–100 %, red > 100 % of the
% way from FLOOR to the limit. FLOOR is 0 for doses, MI, and rises, and the
% baseline tissue temperature for absolute temperatures (RISK_FLOOR), so 37 °C
% against a 39 °C limit is 0 %, not 95 %.
% Returns 'gray' for NaN/empty and 'info' for unlimited metrics.
%
% Use as:
%   color = risk_color(value, limit)
%   color = risk_color(value, limit, floor)
%
% Input:
%   value - numeric scalar to evaluate
%   limit - numeric risk limit (Inf = no limit)
%   floor - value at which the meter starts (default 0)
%
% Output:
%   color - 'green', 'amber', 'red', 'gray', or 'info'
%
% See also: GET_RISK_LIMITS, RISK_FLOOR, GENERATE_SIMULATION_REPORT
    if nargin < 3 || isempty(floor); floor = 0; end
    if isempty(value) || isnan(value)
        color = 'gray';
    elseif isinf(limit)
        color = 'info'; % informational, no limit
    elseif value > limit
        color = 'red';
    elseif value >= floor + 0.5 * (limit - floor)
        color = 'amber';
    else
        color = 'green';
    end
end
