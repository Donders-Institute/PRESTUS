classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_uncertainty_bounds_source < matlab.unittest.TestCase
% TEST_UNCERTAINTY_BOUNDS_SOURCE  Variant media equal the ITRUSST bounds they are mapped to
%
% Independent of functions/uncertainty/gen_uncertainty_bounds.py (which CI runs with --check):
% recomputes every value of config/uncertainty/config_medium_<variant>.yaml from
% tissue_properties/bounds.csv and uncertainty_bound_map.yaml, with the unit conversions
% (attenuation and skull absorption x 2 to 1 MHz, y = 1), for every variant, tissue
% compartment and mapped property, and checks that the files list nothing unmapped.
%
% See also: UNCERTAINTY_MEDIUM_LAYER, UNCERTAINTY_VARIANTS

    methods (Test)

        function versionsAgree(tc)
            map  = yaml.loadFile(fullfile(config_folder(), 'uncertainty_bound_map.yaml'));
            meta = jsondecode(fileread(fullfile(config_folder(), 'tissue_properties', 'meta.json')));
            tc.verifyEqual(char(string(map.source.version)), char(meta.version));
            b = bounds_table(config_folder());
            tc.verifyTrue(all(strcmp(b.version, meta.version)), 'bounds.csv holds one version');
        end

        function everyMappedValueIsItsBound(tc)
            map = yaml.loadFile(fullfile(config_folder(), 'uncertainty_bound_map.yaml'));
            b   = bounds_table(config_folder());
            variants = fieldnames(map.variants);
            tc.verifyEqual(sort(variants), sort({'temp_high'; 'temp_low'; 'trans_high'; 'trans_low'}));
            for v = 1:numel(variants)
                name = variants{v};
                file = yaml.loadFile(fullfile(config_folder(), ['config_medium_' name '.yaml']));
                mp   = file.medium_properties;
                spec = map.variants.(name);
                for tissue = {'brain', 'skull'}
                    t = tissue{1};
                    comps = compartments(t);
                    if ~isfield(spec, t)
                        tc.verifyFalse(any(isfield(mp, comps)), [name ' ' t ' not mapped']);
                        continue
                    end
                    props = fieldnames(spec.(t));
                    for c = 1:numel(comps)
                        expected = struct();
                        for k = 1:numel(props)
                            [key, factor] = prestus_key(t, props{k});
                            expected.(key) = bound_value(b, t, props{k}, char(spec.(t).(props{k}))) * factor;
                            if strcmp(key, 'alpha_coeff'), expected.alpha_power = 1; end
                        end
                        got = mp.(comps{c});
                        tc.verifyEqual(sort(fieldnames(got)), sort(fieldnames(expected)), ...
                            sprintf('%s %s: listed properties', name, comps{c}));
                        for f = fieldnames(expected)'
                            if isfield(got, f{1})
                                tc.verifyEqual(double(got.(f{1})), expected.(f{1}), 'AbsTol', 1e-9, ...
                                    sprintf('%s %s.%s', name, comps{c}, f{1}));
                            end
                        end
                    end
                end
            end
        end

        function wrongBoundIsDetected(tc)
            % Negative control: the other bound of a mapped property differs from the file value.
            map  = yaml.loadFile(fullfile(config_folder(), 'uncertainty_bound_map.yaml'));
            b    = bounds_table(config_folder());
            file = yaml.loadFile(fullfile(config_folder(), 'config_medium_trans_low.yaml'));
            used  = char(map.variants.trans_low.skull.density);
            other = setdiff({'low', 'high'}, {used});
            tc.verifyNotEqual(double(file.medium_properties.skull.density), ...
                bound_value(b, 'skull', 'density', other{1}));
        end

    end
end

function f = config_folder()
    f = fullfile(get_prestus_path(), 'config', 'uncertainty');
end

function b = bounds_table(folder)
    b = readtable(fullfile(folder, 'tissue_properties', 'bounds.csv'), 'TextType', 'char', ...
        'Delimiter', ',', 'VariableNamingRule', 'preserve');
    b.version = cellstr(string(b.version));
end

function v = bound_value(b, tissue, property, bound)
    row = strcmp(b.tissue, tissue) & strcmp(b.property, property) & strcmp(b.bound, bound);
    assert(nnz(row) == 1, 'bounds.csv: %d rows for %s %s %s', nnz(row), tissue, property, bound);
    v = b.value(row);
end

function c = compartments(tissue)
    if strcmp(tissue, 'skull')
        c = {'skull', 'skull_trabecular', 'skull_cortical'};
    else
        c = {tissue};
    end
end

function [key, factor] = prestus_key(tissue, property)
    factor = 1;
    switch property
        case 'attenuation'
            key = 'alpha_coeff'; factor = 2;
        case 'specific_heat'
            key = 'specific_heat_capacity';
        case 'absorption'
            if strcmp(tissue, 'brain')
                key = 'absorption_fraction';
            else
                key = 'absorption_coeff'; factor = 2;
            end
        otherwise
            key = property;
    end
end
