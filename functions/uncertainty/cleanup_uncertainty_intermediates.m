function cleanup_uncertainty_intermediates(parameters)
% CLEANUP_UNCERTAINTY_INTERMEDIATES  Delete preprocessing cache files after uncertainty analysis
%
%   Called by uncertainty_pipeline (MATLAB platform) and by prestus_pipeline
%   (uncertainty report stage) when io.save_matrices is 0.
%
%   Files removed (<affix>: io.preproc_affix, else io.output_affix, as
%   Stage 1 wrote them; see HEAD_CACHE_FILENAME):
%     cache/sub-<id>_<medium>_rotated_scaled<affix>.mat
%     cache/sub-<id>_<medium>_cropped_smoothed<affix>.mat
%
%   Heating results (cache/*_heating_res*.mat) are kept: later analyses
%   read them.
%
% Use as:
%   cleanup_uncertainty_intermediates(parameters)
%
% Input:
%   parameters - PRESTUS config with subject_id and simulation.medium;
%                used by GET_OUTPUT_DIR to resolve the cache folder
%
% See also: GET_OUTPUT_DIR, UNCERTAINTY_PIPELINE

arguments
    parameters (1,1) struct
end

    medium    = char(parameters.simulation.medium);   % a string scalar from YAML would make
                                                     % [subj '_' medium ...] a string array
    subj      = sprintf('sub-%03d', parameters.subject_id);
    cache_dir = fullfile(get_output_dir(parameters), 'cache');

    % Preprocessing cache intermediates
    head_cache = head_cache_filename(parameters, cache_dir);
    delete_if_exists(strrep(head_cache, [subj '_' medium '_cropped_smoothed'], ...
                                        [subj '_' medium '_rotated_scaled']));
    delete_if_exists(head_cache);
end

function delete_if_exists(f)
    if isfile(f)
        delete(f);
        fprintf('[Cleanup] Removed: %s\n', f);
    end
end
