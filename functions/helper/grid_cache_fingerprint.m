function fp = grid_cache_fingerprint(filename)
% GRID_CACHE_FINGERPRINT  Content fingerprint of a grid cache (labels and pseudo-CT)
%
% MD5 over the tissue label map (medium_masks) and, when present, the
% pseudo-CT of a grid cache file, with their sizes and classes. Two grid
% caches with the same fingerprint hold the same head on the same voxels, so
% an acoustic field simulated on one holds for the other. Settings-based
% signatures (CACHE_SIGNATURE, ACOUSTIC_STORE_KEY) cannot tell apart two grids
% built with the same settings by different code: a kept acoustic field
% records the fingerprint of its grid (acoustic_provenance.grid_fingerprint)
% and the async pipeline simulates it again when the grid it would be used on
% has another fingerprint.
%
% Use as:
%   fp = grid_cache_fingerprint(filename)
%
% Input:
%   filename - grid cache (sub-XXX_<medium>_grid_cache<affix>.mat)
%
% Output:
%   fp - 32-character hexadecimal MD5; '' when the file is missing or holds no
%        medium_masks
%
% See also: ACOUSTIC_STORE_KEY, ASYNC_TRANSDUCER_PIPELINE, STRUCT_MD5

    fp = '';
    d = dir(filename);
    if isempty(d) || d.isdir
        return
    end
    % One hash per file version within a MATLAB session (the label map is large)
    persistent memo
    if isempty(memo); memo = containers.Map('KeyType', 'char', 'ValueType', 'char'); end
    id = sprintf('%s|%.10f|%d', filename, d.datenum, d.bytes);
    if isKey(memo, id)
        fp = memo(id);
        return
    end

    vars = who('-file', filename);
    if ~ismember('medium_masks', vars)
        return
    end
    md = java.security.MessageDigest.getInstance('MD5');
    names = {'medium_masks', 'pseudoCT'};
    for k = 1:numel(names)
        if ~ismember(names{k}, vars); continue; end
        S = load(filename, names{k});
        v = S.(names{k});
        if isempty(v) || ~(isnumeric(v) || islogical(v)); continue; end
        md.update(uint8(sprintf('%s|%s|%s|', names{k}, class(v), mat2str(size(v)))));
        if islogical(v); v = uint8(v); end
        md.update(typecast(v(:), 'uint8'));
    end
    bytes = typecast(md.digest(), 'uint8');
    fp = lower(reshape(dec2hex(bytes, 2)', 1, []));
    memo(id) = fp;
end
