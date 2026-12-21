function pct = risk_fraction(value, info)
% RISK_FRACTION  Meter fill of an NSR card [%]: share of the way from the floor to the limit
%
% pct = 100 * (value - floor) / (limit - floor), clamped to [0, 100], with the
% floor from RISK_FLOOR (baseline tissue temperature for maxT_*, else 0).
%
% Use as:
%   pct = risk_fraction(value, info)
%
% Input:
%   value - metric value
%   info  - one entry of GET_RISK_LIMITS (finite limit)
%
% Output:
%   pct - meter fill [%]
%
% See also: RISK_FLOOR, RISK_COLOR, GET_RISK_LIMITS

    f = risk_floor(info);
    pct = min(100, max(0, (value - f) / (info.limit - f) * 100));
end
