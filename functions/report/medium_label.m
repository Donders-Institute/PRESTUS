function s = medium_label(medium, pct_skull)
% MEDIUM_LABEL  Readable name of the simulation medium for report headers.
%
%   s = medium_label(medium)
%   s = medium_label(medium, pct_skull)
%
% Inputs:
%   medium     parameters.simulation.medium ('layered', 'water', 'phantom', ...)
%   pct_skull  true when the skull properties come from a pseudo-CT (optional)
%
% Output:
%   s  plain text, e.g. 'Layered (realistic head)'; unknown media are returned
%      as given. Escape before inserting into HTML.
%
% See also: GENERATE_SIMULATION_REPORT
    if nargin < 2 || isempty(pct_skull); pct_skull = false; end
    medium = char(medium);
    switch lower(medium)
        case 'layered', s = 'Layered (realistic head)';
        case 'water',   s = 'Water (free field)';
        case 'phantom', s = 'Phantom (layered)';
        otherwise,      s = medium;
    end
    if pct_skull
        s = [s ', pseudo-CT skull (continuous properties)'];
    end
end
