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
%   image_histogram_peaks  ucl-bug/petra-to-ct and BabelBrain's PETRA path:
%                          whole image, unit-wide bins on the integer part of
%                          the intensities without the first bin, the two
%                          largest peaks at least peak_distance apart, the
%                          right-most of them
%   brain_percentile       Miscouridou et al. (2022) and BabelBrain's ZTE path:
%                          the given percentile of brain and CSF (charm
%                          1|2|3|9), linear interpolation between order
%                          statistics (numpy's default)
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

    if strcmp(method, 'soft_tissue_peak')
        % rounded as pCT_soft_tissue_value.txt, which earlier pseudo-CTs used
        value = round(double(pct_soft_tissue_peak(simnibs_folder, path_pct, ute_file)), 2);
    else
        ute = double(niftiread(fullfile(path_pct, ute_file)));
        labels = niftiread(fullfile(simnibs_folder, 'final_tissues.nii.gz'));
        assert(isequal(size(ute), size(labels)), 'prestus:pct:normalisationGrid', ...
            'UTE %s and final_tissues.nii.gz are on different grids', ute_file);
        switch method
            case 'head_histogram_peak'
                value = head_histogram_peak(ute(labels > 0 & labels ~= 7 & labels ~= 8));
            case 'image_histogram_peaks'
                value = image_histogram_peaks(ute(:), peak_distance);
            case 'brain_percentile'
                value = percentile_linear(ute(ismember(labels, [1 2 3 9])), percentile);
        end
    end
    assert(isfinite(value) && value > 0, 'prestus:pct:normalisationValue', ...
        'UTE normalisation %s gave %g; check the UTE image and the segmentation', method, value);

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
    % Integer histogram as BabelBrain/petra-to-ct: values truncated to integers,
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
