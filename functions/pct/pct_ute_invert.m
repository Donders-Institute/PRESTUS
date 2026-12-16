function pct_ute_invert(in_file, out_file)
% PCT_UTE_INVERT  Invert UTE contrast: value -> image maximum - value
%
% For UTE images delivered with bone brighter than soft tissue (as
% BabelBrain assumes for GE ZTE). The UTE→HU lines expect bone darker than
% soft tissue, so such an image is inverted before bias correction, as
% BabelBrain's N4BiasCorrec(bInvertValues=True) does. Set pct.ute_invert.
%
% Use as:
%   pct_ute_invert(in_file, out_file)
%
% Input:
%   in_file  - UTE NIfTI (after thresholding at 0)
%   out_file - inverted UTE NIfTI (same header, single precision)
%
% See also: PCT_UTE_NORMALISATION, PCT_CREATE_PCT_RUN

arguments
    in_file  (1,:) char
    out_file (1,:) char
end

    info = niftiinfo(in_file);
    % niftiread returns stored values: apply the header scaling, store unscaled
    slope = info.MultiplicativeScaling;
    if slope == 0
        slope = 1;
    end
    v = double(niftiread(info)) * slope + info.AdditiveOffset;
    v = max(v(:)) - v;
    info.Datatype = 'single';
    info.BitsPerPixel = 32;
    info.MultiplicativeScaling = 1;
    info.AdditiveOffset = 0;
    [folder, name] = fileparts(out_file);
    name = regexprep(name, '\.nii$', '');
    niftiwrite(single(v), fullfile(folder, name), info, 'Compressed', true);
end
