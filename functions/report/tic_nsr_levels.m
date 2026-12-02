function [ti_limit, max_exposure_s] = tic_nsr_levels(exposure_s, ti)
% TIC_NSR_LEVELS  ITRUSST thermal-index levels and exposure times (Table 1)
%
% ITRUSST (Aubry et al., 2025, Table 1 and TUS Safety Consideration 4) lists
% the maximum exposure time per thermal-index band as one of four
% alternative thermal criteria for non-significant risk:
%     TI <= 1.5          no time limit
%     1.5 < TI <= 2.0    80 min
%     2.0 < TI <= 2.5    40 min
%     2.5 < TI <= 3.0    10 min
%     3.0 < TI <= 4.0    160 s
%     4.0 < TI <= 5.0    40 s
%     5.0 < TI <= 6.0    10 s
%     TI > 6.0           no non-significant-risk level
%
% Use as:
%   ti_limit = tic_nsr_levels(exposure_s)
%   [ti_limit, max_exposure_s] = tic_nsr_levels(exposure_s, ti)
%
% Input:
%   exposure_s - exposure duration of the protocol [s]; NaN = unknown
%   ti         - thermal index (TIC) to look up (default NaN)
%
% Output:
%   ti_limit       - highest TI that stays within the levels for exposure_s;
%                    Inf when exposure_s is unknown, 1.5 beyond 80 min
%   max_exposure_s - longest exposure allowed at ti [s]; Inf for TI <= 1.5,
%                    0 for TI > 6, NaN for an unknown TI
%
% See also: COMPUTE_TIC, GET_RISK_LIMITS

    arguments
        exposure_s (1,1) double
        ti         (1,1) double = NaN
    end

    upper_ti = [2.0 2.5 3.0 4.0 5.0 6.0];
    time_s   = [80*60 40*60 10*60 160 40 10];

    if isnan(exposure_s) || exposure_s <= 0
        ti_limit = Inf;
    else
        allowed = upper_ti(time_s >= exposure_s);
        if isempty(allowed)
            ti_limit = 1.5;
        else
            ti_limit = max(allowed);
        end
    end

    if isnan(ti)
        max_exposure_s = NaN;
    elseif ti <= 1.5
        max_exposure_s = Inf;
    elseif ti > 6.0
        max_exposure_s = 0;
    else
        max_exposure_s = time_s(find(ti <= upper_ti, 1));
    end
end
