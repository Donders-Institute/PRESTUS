function value = pct_ute_normalisation(simnibs_folder, path_pct, method, ute_file, percentile, peak_distance)
% PCT_UTE_NORMALISATION  Divisor that normalises a bias-corrected UTE before the UTE→HU line
%
% A UTE→HU line holds only on the UTE scale it was fitted on, so each
% published line comes with its own normalisation. This function returns
% the divisor of one of four rules and writes it to pCT_ute_norm_value.txt
% in path_pct, which PCT_CREATE_PSEUDOCT.SH reads.
%
%   soft_tissue_peak       PRESTUS default (PCT_SOFT_TISSUE_PEAK): grey and
%                          white matter (charm 1|2), log-intensity histogram,
%                          centre of the fullest bin
%   head_histogram_peak    petra2density (normalize_petra): head voxels that
%                          are not bone (charm label > 0, not 7|8), 100 equal
%                          bins over their range, centre of the fullest bin
%   image_histogram_peaks  ucl-bug/petra-to-ct on the head-masked image
%                          (PETRA default): voxels outside the head (charm
%                          label 0) set to 0, unit-wide bins on the integer
%                          part of the intensities without the first bin, the
%                          two largest peaks at least peak_distance apart, the
%                          right-most of them. The mask matters: a PETRA image
%                          with a noisy, non-zero background otherwise peaks
%                          on the background (sub-009, sub-101: divisor 278)
%   brain_percentile       Miscouridou et al. (2022) (ZTE default):
%                          the given percentile of brain and CSF (charm
%                          1|2|3|9), linear interpolation between order
%                          statistics (numpy's default)
%
% Plausibility check: every rule refers to brain or soft tissue, so the
% median of grey and white matter (charm 1|2) divided by the divisor must
% lie within [1/3, 3]; otherwise the run stops (prestus:pct:normalisationImplausible).
% A rule that locks onto another intensity, e.g. a background-noise peak of
% the whole-image histogram, would otherwise map the skull to air. Skipped
% when the segmentation holds no grey or white matter.
%
% Use as:
%   value = pct_ute_normalisation(simnibs_folder, path_pct, method)
%   value = pct_ute_normalisation(simnibs_folder, path_pct, method, ute_file, percentile, peak_distance)
%
% Input:
%   simnibs_folder - subject's m2m folder (final_tissues.nii.gz)
%   path_pct       - pCT processing folder (debug_pct/)
%   method         - one of the four rules above
%   ute_file       - bias-corrected UTE in path_pct (default 'UTE_reg_thr0_corr.nii.gz')
%   percentile     - percentile for brain_percentile (default 95)
%   peak_distance  - minimum peak spacing for image_histogram_peaks, in
%                    intensity units (default 50)
%
% Output:
%   value - the divisor (normalised UTE = UTE / value)
%
% See also: PCT_SOFT_TISSUE_PEAK, PCT_CREATE_PCT_RUN, PCT_SIGNATURE

arguments
    simnibs_folder (1,:) char
    path_pct       (1,:) char
    method         (1,:) char {mustBeMember(method, {'soft_tissue_peak', 'head_histogram_peak', ...
                                   'image_histogram_peaks', 'brain_percentile'})}
    ute_file       (1,:) char = 'UTE_reg_thr0_corr.nii.gz'
    percentile     (1,1) double {mustBeInRange(percentile, 0, 100)} = 95
    peak_distance  (1,1) double {mustBePositive} = 50
end

    ute = double(niftiread(fullfile(path_pct, ute_file)));
    labels = niftiread(fullfile(simnibs_folder, 'final_tissues.nii.gz'));
    assert(isequal(size(ute), size(labels)), 'prestus:pct:normalisationGrid', ...
        'UTE %s and final_tissues.nii.gz are on different grids', ute_file);
    if strcmp(method, 'soft_tissue_peak')
        % rounded as pCT_soft_tissue_value.txt, which earlier pseudo-CTs used
        value = round(double(pct_soft_tissue_peak(simnibs_folder, path_pct, ute_file)), 2);
    else
        switch method
            case 'head_histogram_peak'
                value = head_histogram_peak(ute(labels > 0 & labels ~= 7 & labels ~= 8));
            case 'image_histogram_peaks'
                % Background to 0, so the dropped first bin holds it
                masked = ute;
                masked(labels == 0) = 0;
                value = image_histogram_peaks(masked(:), peak_distance);
            case 'brain_percentile'
                value = percentile_linear(ute(ismember(labels, [1 2 3 9])), percentile);
        end
    end
    assert(isfinite(value) && value > 0, 'prestus:pct:normalisationValue', ...
        'UTE normalisation %s gave %g; check the UTE image and the segmentation', method, value);

    % Plausibility: grey and white matter must normalise to about 1
    gm_wm = ute(ismember(labels, [1 2]));
    if ~isempty(gm_wm)
        ratio = median(gm_wm) / value;
        fprintf('UTE normalisation (%s): grey/white matter median / divisor = %.2f\n', method, ratio);
        assert(ratio >= 1/3 && ratio <= 3, 'prestus:pct:normalisationImplausible', ...
            ['UTE normalisation %s gave divisor %g, but the grey/white matter median is %g (ratio %.2f, ' ...
             'expected 1/3 to 3). The rule did not find brain or soft-tissue intensity in this image, and the ' ...
             'skull would be mapped wrongly. Set pct.ute_normalisation to another rule (e.g. soft_tissue_peak), ' ...
             'and check pct.ute_invert and the UTE image.'], method, value, median(gm_wm), ratio);
    end

    fprintf('UTE normalisation (%s): divisor %.4f\n', method, value);
    fid = fopen(fullfile(path_pct, 'pCT_ute_norm_value.txt'), 'w');
    fprintf(fid, '%.6f\n', value);
    fclose(fid);
end

function value = head_histogram_peak(x)
    % numpy.histogram(x, bins=100): equal bins from min to max, centre of the fullest
    e = linspace(min(x), max(x), 101);
    c = histcounts(x, e);
    [~, k] = max(c);
    value = (e(k) + e(k + 1)) / 2;
end

function value = image_histogram_peaks(x, peak_distance)
    % Integer histogram as ucl-bug/petra-to-ct: values truncated to integers,
    % one bin per integer, the first bin dropped
    x = fix(x);
    lo = min(x); hi = max(x);
    assert(hi - lo <= 2^16 - 1, 'prestus:pct:normalisationRange', ...
        'UTE intensity range %g exceeds 2^16; image_histogram_peaks needs raw scanner intensities', hi - lo);
    centres = lo:hi;
    counts = accumarray(x - lo + 1, 1, [numel(centres) 1])';
    centres = centres(2:end); counts = counts(2:end);
    locs = find_peaks_spaced(counts, peak_distance);
    assert(~isempty(locs), 'prestus:pct:normalisationPeaks', 'No histogram peak found in the UTE image');
    [~, order] = sort(counts(locs), 'descend');
    locs = locs(order(1:min(2, numel(order))));
    value = max(centres(locs));
end

function locs = find_peaks_spaced(y, distance)
    % Local maxima (flat tops: middle sample), then, from the highest down,
    % remove lower peaks closer than distance samples (scipy.signal.find_peaks)
    n = numel(y);
    locs = [];
    i = 2;
    while i < n
        if y(i) > y(i - 1)
            j = i;
            while j < n && y(j + 1) == y(i)
                j = j + 1;
            end
            if j < n && y(j + 1) < y(i)
                locs(end + 1) = floor((i + j) / 2); %#ok<AGROW>
            end
            i = j + 1;
        else
            i = i + 1;
        end
    end
    if numel(locs) < 2 || distance <= 1
        return
    end
    keep = true(size(locs));
    [~, order] = sort(y(locs), 'descend');
    for k = order
        if ~keep(k)
            continue
        end
        close_by = abs(locs - locs(k)) < distance;
        close_by(k) = false;
        keep(close_by) = false;
    end
    locs = locs(keep);
end

function value = percentile_linear(x, p)
    % numpy.percentile(x, p), method 'linear'
    x = sort(x(:));
    pos = (numel(x) - 1) * p / 100 + 1;
    lo = floor(pos);
    hi = min(lo + 1, numel(x));
    value = x(lo) + (pos - lo) * (x(hi) - x(lo));
end
