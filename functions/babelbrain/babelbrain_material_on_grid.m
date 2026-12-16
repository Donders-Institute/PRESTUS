function sensor_data = babelbrain_material_on_grid(sensor_data, m1, h5_path, ds_names, parameters)
% BABELBRAIN_MATERIAL_ON_GRID  BabelBrain's material map and medium on the PRESTUS grid
%
% Use as:
%   sensor_data = babelbrain_material_on_grid(sensor_data, m1, h5_path, ds_names, parameters)
%
% Input:
%   m1        - BabelBrain /MaterialMap index + 1 on the PRESTUS grid (0 = outside its domain)
%   h5_path   - BabelBrain DataForSim .h5 (for /Material)
%   ds_names  - dataset names in h5_path
%   parameters- PRESTUS config struct (babelbrain.medium, babelbrain.ct_mapping)
%
% Output (fields added to sensor_data):
%   babelbrain_material_map - tissue labels (0 water, 1 skin, 2 cortical, 3 trabecular,
%       4 brain) for tissue masking; label path only: with babelbrain.medium 'prestus'
%       or a ct_mapping the indices are property classes or HU levels, not tissues, and
%       acoustic_analysis uses medium_masks instead.
%   babelbrain_medium - density [kg/m^3], sound_speed [m/s] and attenuation at the
%       drive frequency alpha_np [Np/m] that BabelBrain simulated (its /Material rows),
%       NaN outside its domain; in_domain logical. acoustic_analysis converts pressure
%       to intensity with it, and acoustic_stage writes it as the run's property maps.
%
% See also: READ_BABELBRAIN_OUTPUT, BABELBRAIN_PROPERTY_MAPS, BB_TISSUEMASK_BINARY

bb = struct();
if isfield(parameters, 'babelbrain'); bb = parameters.babelbrain; end
is_prestus_medium = isfield(bb, 'medium') && strcmpi(char(string(bb.medium)), 'prestus');
has_ct = isfield(bb, 'ct_mapping') && ~isempty(bb.ct_mapping) && strlength(string(bb.ct_mapping)) > 0;
if ~is_prestus_medium && ~has_ct
    sensor_data.babelbrain_material_map = max(m1 - 1, 0);   % outside the domain counts as water
end
if ~any(strcmp(ds_names, 'Material'))
    return
end
M = double(h5read(h5_path, '/Material')).';   % h5read reverses numpy (N x 5) to (5 x N)
in = m1 > 0;
idx = round(m1(in));
if any(idx > size(M, 1))
    warning('read_babelbrain_output:materialIndexRange', ...
        'MaterialMap holds index %d, /Material has %d rows; clamped.', max(idx) - 1, size(M, 1));
    idx = min(idx, size(M, 1));
end
bbm = struct('in_domain', in);
for c = {{'density', 1}, {'sound_speed', 2}, {'alpha_np', 4}}
    v = NaN(size(m1), 'single');
    v(in) = M(idx, c{1}{2});
    bbm.(c{1}{1}) = v;
end
sensor_data.babelbrain_medium = bbm;
end
