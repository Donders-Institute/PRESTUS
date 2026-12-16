function model = air_model(parameters)
% AIR_MODEL  How internal air enters the acoustic simulation (headmodel.air_cavities.model)
%
% 'none' (default): air is filled like water and only reported (beam-path
% check). 'pressure_off' (experimental): the pressure in air is held at
% zero (k-Wave and jwave; BabelBrain receives the air mask).
%
% Use as:
%   model = air_model(parameters)
%
% See also: AIR_PRESSURE_OFF_SOURCE, AIR_CAVITY_MASK

    model = 'none';
    if isfield(parameters, 'headmodel') && isfield(parameters.headmodel, 'air_cavities') && ...
            isstruct(parameters.headmodel.air_cavities) && ...
            isfield(parameters.headmodel.air_cavities, 'model') && ...
            ~isempty(parameters.headmodel.air_cavities.model)
        model = lower(char(parameters.headmodel.air_cavities.model));
    end
    if ~ismember(model, {'none', 'pressure_off'})
        error('air_model:unknown', ...
            'headmodel.air_cavities.model must be ''none'' or ''pressure_off'' (got ''%s'').', model);
    end
end
