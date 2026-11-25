function opt = ear_options(placement)
% EAR_OPTIONS  placement.ears with its defaults
%
% Use as:
%   opt = ear_options(parameters.placement)
%
% Input:
%   placement - the placement config struct (may lack the ears block)
%
% Output:
%   opt - struct with ignore_in_clearance and avoid_in_heuristic (logical),
%         posterior_shift_mm, search_radius_mm and opening_radius_mm
%
% See also: EAR_MASK, EAR_POINTS_RAS, CHECK_TRANSDUCER_HEAD_CLEARANCE, TP_EAR_CANDIDATES

arguments
    placement (1,1) struct
end

    opt = struct('ignore_in_clearance', true, 'avoid_in_heuristic', true, ...
        'posterior_shift_mm', 15, 'search_radius_mm', 40, 'opening_radius_mm', 8);
    if isfield(placement, 'ears') && isstruct(placement.ears)
        for f = fieldnames(opt)'
            if isfield(placement.ears, f{1}) && ~isempty(placement.ears.(f{1}))
                opt.(f{1}) = double(placement.ears.(f{1}));
            end
        end
    end
    opt.ignore_in_clearance = logical(opt.ignore_in_clearance);
    opt.avoid_in_heuristic = logical(opt.avoid_in_heuristic);
end
