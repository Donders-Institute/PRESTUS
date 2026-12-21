function f = risk_floor(info)
% RISK_FLOOR  Value at which an NSR meter starts: the baseline for absolute temperatures, else 0
%
% Absolute temperatures (maxT_*) start from the tissue's baseline temperature,
% so their meter and colour show the share of the way from baseline to the
% 39 °C limit. GET_RISK_LIMITS stores that baseline as info.floor; every other
% metric (rises, doses, MI, TIC) starts at 0.
%
% Use as:
%   f = risk_floor(info)
%
% Input:
%   info - one entry of GET_RISK_LIMITS (struct with label, limit, unit, and
%          optionally floor)
%
% Output:
%   f - meter start value (0 when info has no floor)
%
% See also: GET_RISK_LIMITS, RISK_COLOR, RISK_FRACTION

    f = 0;
    if isstruct(info) && isfield(info, 'floor') && ~isempty(info.floor) && isfinite(info.floor)
        f = double(info.floor);
    end
end
