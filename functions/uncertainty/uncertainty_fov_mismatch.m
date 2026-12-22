function mismatch = uncertainty_fov_mismatch(t_full, t_fov, temp_0, tol_pct)
% UNCERTAINTY_FOV_MISMATCH  Which metrics a partial acoustic FOV estimates reliably
%
% With simulation.uncertainty_fov = 'partial', the default medium is simulated
% twice: on the whole grid and in the partial acoustic FOV the bound variants
% use. This function compares the two metrics tables. An intensity,
% pressure, MI, temperature, thermal-dose, or TIC metric whose partial-FOV
% value lies within tol_pct of the whole-grid value is reliable: the bound
% variants' values are reported as simulated. Above tol_pct, when the
% difference cannot be computed, and for focus geometry and other
% 'geometry' metrics (UNCERTAINTY_FOV_METRIC_KIND) a partial FOV cannot
% estimate the metric reliably, and the report shows no bounds for it.
%
% Basis of the 5 % default: whole-grid validation on Ernie at two placements
% (local/uncertainty_fov_ernie_job.m; 2026-11-24 frontal pose, 2026-12-22
% tutorial pose). Every reliable metric was within 3.8 % of the whole grid
% in all four bound variants (286 variant-metric pairs); at 10 % the Trans-L
% target pressure was 7.6 % and 17.3 % off. Metrics failing the criterion
% included tissue means (the FOV cuts the tissue), target and air-cavity
% metrics, and at one placement brain ISPPA (default medium -5.1 %).
%
% The difference is taken on the value, and for absolute temperatures
% (maxT*, endT*) on the rise above the tissue's baseline.
%
% Use as:
%   mismatch = uncertainty_fov_mismatch(t_full, t_fov)
%   mismatch = uncertainty_fov_mismatch(t_full, t_fov, temp_0)
%   mismatch = uncertainty_fov_mismatch(t_full, t_fov, temp_0, tol_pct)
%
% Input:
%   t_full  - metrics table of the default medium on the whole grid
%   t_fov   - metrics table of the default medium in the partial FOV
%   temp_0  - baseline temperatures [deg C]: struct with one field per tissue
%             (thermal.temp_0), or a scalar; tissues it lacks, and metrics
%             without a tissue suffix, use 37 (default: 37)
%   tol_pct - largest |difference| [%] of a reliable metric (default: 5)
%
% Output:
%   mismatch - table with one row per numeric metric of both tables:
%              metric, kind, baseline, full, fov, diff_pct, reliable
%              (diff_pct = 100 * (fov - full) / full, on the rise for 'rise'
%              metrics; NaN when not computable; last table row is used).
%              Equal values (also both zero) of a 'value' or 'rise' metric
%              are reliable; a 'geometry' metric never is.
%
% See also: UNCERTAINTY_FOV_METRIC_KIND, UNCERTAINTY_PIPELINE, GENERATE_UNCERTAINTY_REPORT

arguments
    t_full  table
    t_fov   table
    temp_0  = 37
    tol_pct (1,1) double {mustBeNonnegative} = 5
end

names = intersect(t_full.Properties.VariableNames, t_fov.Properties.VariableNames, 'stable');
keep  = cellfun(@(n) isnumeric(t_full.(n)) && isnumeric(t_fov.(n)) && ...
                     ~isempty(t_full.(n)) && ~isempty(t_fov.(n)), names);
names = names(keep);
n     = numel(names);

kind     = cell(n, 1);
baseline = NaN(n, 1);
full     = NaN(n, 1);
fov      = NaN(n, 1);
diff_pct = NaN(n, 1);
reliable = false(n, 1);
for m = 1:n
    kind{m} = uncertainty_fov_metric_kind(names{m});
    full(m) = double(t_full.(names{m})(end));
    fov(m)  = double(t_fov.(names{m})(end));
    a = full(m); b = fov(m);
    if strcmp(kind{m}, 'rise')
        baseline(m) = uncertainty_fov_baseline(names{m}, temp_0);
        a = a - baseline(m); b = b - baseline(m);
    end
    if ~(isfinite(a) && isfinite(b))
        continue
    end
    if a == b
        diff_pct(m) = 0;
    elseif a ~= 0
        diff_pct(m) = 100 * (b - a) / abs(a);
    end
    reliable(m) = ~strcmp(kind{m}, 'geometry') && isfinite(diff_pct(m)) && abs(diff_pct(m)) <= tol_pct;
end

mismatch = table(names(:), kind, baseline, full, fov, diff_pct, reliable, ...
    'VariableNames', {'metric', 'kind', 'baseline', 'full', 'fov', 'diff_pct', 'reliable'});
end
