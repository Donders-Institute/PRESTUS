function src = uncertainty_bounds_source()
% UNCERTAINTY_BOUNDS_SOURCE  Data set behind the uncertainty variant bounds, for reports
%
% Reads config/uncertainty/uncertainty_bound_map.yaml (the file the variant media are generated
% from, GEN_UNCERTAINTY_BOUNDS.PY), so the reports name the same release as the shipped bounds.
%
% Use as:
%   src = uncertainty_bounds_source()
%
% Output:
%   src - struct with fields
%         .version        data set version, e.g. '0.2.3'
%         .doi            version DOI, e.g. '10.5281/zenodo.25527410'
%         .url            'https://doi.org/<doi>'
%         .name           'ITRUSST Tissue Properties Database v0.2.3'
%         .dataset_short  in-text citation of the data set
%         .dataset_html   reference-list entry of the data set (HTML, DOI linked)
%         .paper_short    in-text citation of the paper that derives the variants
%         .paper_html     reference-list entry of that paper (HTML)
%
% See also: UNCERTAINTY_MEDIUM_LAYER, GENERATE_UNCERTAINTY_REPORT, GENERATE_SIMULATION_REPORT

    file = fullfile(get_prestus_path(), 'config', 'uncertainty', 'uncertainty_bound_map.yaml');
    if ~isfile(file)
        error('uncertainty_bounds_source:fileNotFound', 'Bound map not found: %s', file);
    end
    map = yaml.loadFile(file);
    s   = map.source;
    c   = s.citations;
    src = struct();
    src.version       = char(string(s.version));
    src.doi           = char(string(s.doi));
    src.url           = ['https://doi.org/' src.doi];
    src.name          = ['ITRUSST Tissue Properties Database v' src.version];
    src.dataset_short = char(string(c.dataset.short));
    src.dataset_html  = reference_html(c.dataset.text);
    src.paper_short   = char(string(c.paper.short));
    src.paper_html    = reference_html(c.paper.text);
end

function html = reference_html(text)
% Escape a reference and link its https URLs.
    text = strtrim(regexprep(char(string(text)), '\s+', ' '));
    html = html_utils.escape(text);
    html = regexprep(html, '(https://\S+?)(\.?)$', ...
        '<a href="$1" target="_blank" rel="noopener">$1</a>$2');
end
