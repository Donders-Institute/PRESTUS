function [parameters, info] = pct_ute_preset(parameters)
% PCT_UTE_PRESET  Fill the pseudo-CT UTE settings from the UTE sequence
%
% pct.skull_mapping, pct.ute_normalisation and pct.ute_invert left empty take
% the published settings for the sequence in pct.ute_sequence:
%   'petra' - skull_mapping 'cph2025', ute_normalisation 'image_histogram_peaks', ute_invert 0
%             (petra2density line, ucl-bug/petra-to-ct normalisation)
%   'zte'   - skull_mapping 'miscouridou', ute_normalisation 'brain_percentile', ute_invert 0
%             (Miscouridou et al., 2022; bone is dark in a ZTE as acquired)
% With pct.ute_sequence 'auto' (or empty) the sequence is read from the UTE
% image (path.anat, path.t2_pattern): first its JSON sidecar (the dcm2niix/BIDS
% fields SequenceName, PulseSequenceName, PulseSequenceDetails, ProtocolName and
% SeriesDescription), then its file name, each searched for 'petra' or 'zte'.
% When the sequence cannot be found but pct.skull_mapping names one of these
% two lines, the remaining keys follow that line's sequence (cph2025: PETRA,
% miscouridou: ZTE). Keys already set are kept; empty strings ("" from a YAML
% '') and YAML nulls (~) count as unset and are returned as '' and []. Otherwise the keys stay empty;
% PCT_SIGNATURE then stops and asks for pct.ute_sequence.
%
% Use as:
%   [parameters, info] = pct_ute_preset(parameters)
%
% Input:
%   parameters - PRESTUS parameter struct (pct.*, path.anat, path.t2_pattern, subject_id)
%
% Output:
%   parameters - with the empty keys filled where the sequence is known
%   info       - struct: sequence ('petra' | 'zte' | ''), source (where the sequence came from)
%
% See also: PCT_SIGNATURE, PCT_CREATE_PCT_RUN, LOAD_PARAMETERS

arguments
    parameters (1,1) struct
end

    info = struct('sequence', '', 'source', '');
    keys = {'skull_mapping', 'ute_normalisation', 'ute_invert'};
    % yaml.load reads a quoted '' in a config file as the string "", and a ~
    % (config_default's pct.ute_invert) as a yaml.Null object; isempty catches
    % neither: store them as '' and [] so every later check sees them unset
    for k = [keys, {'ute_sequence'}]
        v = get_field(parameters, {'pct', k{1}}, []);
        if isstring(v) && all(strlength(v) == 0)
            parameters.pct.(k{1}) = '';
        elseif isa(v, 'yaml.Null')
            parameters.pct.(k{1}) = [];
        end
    end
    pct = get_field(parameters, {'pct'}, struct());
    unset = cellfun(@(k) isempty(get_field(pct, {k}, [])), keys);
    if ~any(unset)
        return
    end

    seq = lower(strtrim(as_text(get_field(pct, {'ute_sequence'}, ''))));
    if isempty(seq) || strcmp(seq, 'auto')
        [seq, info.source] = infer_sequence(parameters);
    else
        assert(any(strcmp(seq, {'petra', 'zte'})), 'prestus:pct:unknownUteSequence', ...
            'pct.ute_sequence ''%s'' is not one of: auto, petra, zte', seq);
        info.source = 'pct.ute_sequence';
    end
    if isempty(seq)
        % sequence unknown: a set skull_mapping that is one of the two lines names it
        line_seq = struct('cph2025', 'petra', 'miscouridou', 'zte');
        mapping = lower(as_text(get_field(pct, {'skull_mapping'}, '')));
        if isvarname(mapping) && isfield(line_seq, mapping)
            seq = line_seq.(mapping);
            info.source = sprintf('pct.skull_mapping ''%s''', mapping);
        end
    end
    info.sequence = seq;
    if isempty(seq)
        return
    end

    preset = struct('petra', {{'cph2025', 'image_histogram_peaks', 0}}, ...
                    'zte',   {{'miscouridou', 'brain_percentile', 0}});
    vals = preset.(seq);
    for i = find(unset)
        parameters.pct.(keys{i}) = vals{i};
    end
end


function [seq, source] = infer_sequence(parameters)
% The sequence named in the UTE image's JSON sidecar, else in its file name
    seq = '';
    source = '';
    anat    = as_text(get_field(parameters, {'path', 'anat'}, ''));
    pattern = as_text(get_field(parameters, {'path', 't2_pattern'}, ''));
    if isempty(anat) || isempty(pattern)
        return
    end
    d = dir(fullfile(anat, sprintf(pattern, get_field(parameters, {'subject_id'}, 0))));
    if isempty(d)
        return
    end
    ute_file = fullfile(d(1).folder, d(1).name);

    sidecar = regexprep(ute_file, '\.nii(\.gz)?$', '.json');
    if ~strcmp(sidecar, ute_file) && isfile(sidecar)
        try
            js = jsondecode(fileread(sidecar));
            txt = '';
            for f = {'SequenceName', 'PulseSequenceName', 'PulseSequenceDetails', 'ProtocolName', 'SeriesDescription'}
                if isfield(js, f{1}) && (ischar(js.(f{1})) || isstring(js.(f{1})))
                    txt = [txt ' ' char(js.(f{1}))]; %#ok<AGROW>
                end
            end
            seq = match_sequence(txt);
            if ~isempty(seq)
                source = sprintf('JSON sidecar %s', sidecar);
                return
            end
        catch ME  % best-effort: an unreadable sidecar falls back to the file name
            warning('prestus:pct:uteSidecarUnreadable', 'Could not read %s: %s', sidecar, ME.message);
        end
    end

    seq = match_sequence(d(1).name);
    if ~isempty(seq)
        source = sprintf('file name %s', d(1).name);
    end
end


function seq = match_sequence(txt)
% 'petra' or 'zte' when exactly one of them occurs in txt (case-insensitive)
    txt = lower(char(txt));
    is_petra = contains(txt, 'petra');
    is_zte   = contains(txt, 'zte');
    if is_petra && ~is_zte
        seq = 'petra';
    elseif is_zte && ~is_petra
        seq = 'zte';
    else
        seq = '';
    end
end


function t = as_text(x)
% char of a text value; '' for an empty one ([] from YAML ~ or an empty key)
    if isempty(x)
        t = '';
    else
        t = char(string(x));
    end
end
