function [sig, skull_mapping, ute] = pct_signature(parameters)
% PCT_SIGNATURE  Settings a pseudo-CT depends on, and the resolved skull mapping
%
% Recorded in the pseudo-CT's sidecar (pseudoCT.json) when it is generated and
% compared when an existing pseudo-CT is reused (PREPROC_SEGMENTATION). Only
% the UTE→HU skull mapping, the UTE inversion and normalisation, and the
% segmentation (SEGMENTATION_FINGERPRINT) change pseudoCT.nii.gz; the pct.mapping_* keys act later, in the medium
% stage, and pct.debug only keeps intermediate files.
%
% Use as:
%   [sig, skull_mapping, ute] = pct_signature(parameters)
%
% Input:
%   parameters - PRESTUS parameter struct (pct.skull_mapping, pct.custom_*,
%                pct.ute_invert, pct.ute_normalisation*, pct.ute_peak_distance)
%
% Output:
%   sig           - struct: signature_version, skull_mapping, segmentation;
%                   ute_invert / ute_normalisation / ute_normalisation_percentile /
%                   ute_peak_distance only when they differ from the defaults, so
%                   pseudo-CTs made before these settings existed still match
%   skull_mapping - mapping passed to pct_create_pseudoCT.sh ('kosciessa', ...,
%                   or 'custom:<slope>:<intercept>')
%   ute           - struct: invert (0|1), normalisation, percentile, peak_distance
%                   (resolved, passed to pct_create_pseudoCT.sh)
%
% See also: PCT_CREATE_PCT_RUN, CHECK_SIDECAR_SIGNATURE

arguments
    parameters (1,1) struct
end

    skull_mapping = 'kosciessa';
    if isfield(parameters, 'pct') && isfield(parameters.pct, 'skull_mapping') ...
            && ~isempty(parameters.pct.skull_mapping)
        skull_mapping = char(parameters.pct.skull_mapping);
    end
    if strcmp(skull_mapping, 'custom')
        % user-defined linear map, passed to the shell script as custom:<slope>:<intercept>
        assert(isfield(parameters.pct, 'custom_slope') && isfield(parameters.pct, 'custom_intercept') && ...
            isscalar(parameters.pct.custom_slope) && isscalar(parameters.pct.custom_intercept), ...
            'pct.skull_mapping = ''custom'' needs scalar pct.custom_slope and pct.custom_intercept');
        skull_mapping = sprintf('custom:%.10g:%.10g', parameters.pct.custom_slope, parameters.pct.custom_intercept);
    end

    sig = struct('signature_version', 1, 'skull_mapping', skull_mapping);

    % UTE inversion and normalisation (PCT_UTE_INVERT, PCT_UTE_NORMALISATION)
    defaults = struct('invert', 0, 'normalisation', 'soft_tissue_peak', ...
        'percentile', 95, 'peak_distance', 50);
    keys = struct('invert', 'ute_invert', 'normalisation', 'ute_normalisation', ...
        'percentile', 'ute_normalisation_percentile', 'peak_distance', 'ute_peak_distance');
    ute = defaults;
    for f = fieldnames(keys)'
        key = keys.(f{1});
        if isfield(parameters, 'pct') && isfield(parameters.pct, key) && ~isempty(parameters.pct.(key))
            ute.(f{1}) = parameters.pct.(key);
        end
    end
    ute.invert = double(logical(ute.invert));
    ute.normalisation = char(ute.normalisation);
    valid = {'soft_tissue_peak', 'head_histogram_peak', 'image_histogram_peaks', 'brain_percentile'};
    assert(any(strcmp(ute.normalisation, valid)), 'prestus:pct:unknownNormalisation', ...
        'pct.ute_normalisation ''%s'' is not one of: %s', ute.normalisation, strjoin(valid, ', '));
    assert(isscalar(ute.percentile) && ute.percentile >= 0 && ute.percentile <= 100, ...
        'prestus:pct:badPercentile', 'pct.ute_normalisation_percentile must be a scalar in [0, 100]');
    assert(isscalar(ute.peak_distance) && ute.peak_distance > 0, ...
        'prestus:pct:badPeakDistance', 'pct.ute_peak_distance must be a positive scalar');
    % record only what differs from the defaults (and only the settings the
    % chosen rule uses), so earlier sidecars keep matching
    if ute.invert ~= defaults.invert
        sig.ute_invert = ute.invert;
    end
    if ~strcmp(ute.normalisation, defaults.normalisation)
        sig.ute_normalisation = ute.normalisation;
    end
    if strcmp(ute.normalisation, 'brain_percentile')
        sig.ute_normalisation_percentile = ute.percentile;
    elseif strcmp(ute.normalisation, 'image_histogram_peaks')
        sig.ute_peak_distance = ute.peak_distance;
    end
    % The pseudo-CT uses the SimNIBS segmentation's tissue masks: a re-run of
    % charm changes it (field only when there is a segmentation)
    fp = segmentation_fingerprint(parameters);
    if ~isempty(fp)
        sig.segmentation = fp;
    end
end
