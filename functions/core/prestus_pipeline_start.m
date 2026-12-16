function [job_id, jobs] = prestus_pipeline_start(parameters, options, legacy_options)
% PRESTUS_PIPELINE_START  Universal PRESTUS pipeline launcher for MATLAB, SLURM, and qsub
%
% Auto-detects the execution platform (matlab / slurm / qsub) via
% hpc_detect_system and dispatches accordingly. On MATLAB, calls
% prestus_pipeline directly. On HPC, serialises parameters to a temp .mat
% file, generates a bootstrap .m script, and submits via hpc_submit_job.
% When parameters.simulation.uncertainty is true, delegates to
% uncertainty_pipeline on every platform (it nests an async or multi-ISPPA
% run inside each variant). When parameters.simulation.transducer_coupling is
% 'async' and multiple transducers are present, delegates to
% async_transducer_pipeline instead of direct submission.
%
% Use as:
%   prestus_pipeline_start(parameters)
%   prestus_pipeline_start(parameters, options)
%   job_id = prestus_pipeline_start(parameters)
%   job_id = prestus_pipeline_start(parameters, options)
%   [job_id, jobs] = prestus_pipeline_start(...)
%   prestus_pipeline_start(subject_id, parameters, options)  % before v0.6.0; warns
%
% Input:
%   parameters - PRESTUS config; must contain subject_id; platform field
%                controls dispatch ('matlab','slurm','qsub','auto')
%   options    - pipeline options (optional, default: struct());
%                .sequential_configs — struct of loaded follow-up configs, fields
%                  config_2, config_3, … (load_parameters output; run in field-number order)
%
% Output:
%   job_id     - HPC scheduler job ID; [] when platform is 'matlab' and for
%                pipelines that submit a job graph (async, multi-ISPPA, uncertainty)
%   jobs       - async multi-transducer mode on HPC: the job IDs submitted per
%                stage (fields preproc, acoustic, combine, thermal, water; see
%                ASYNC_TRANSDUCER_PIPELINE), e.g. to make later jobs depend on
%                the acoustic fields. Uncertainty mode: field .all, every job
%                submitted (see UNCERTAINTY_PIPELINE). Pose workflow: the jobs of
%                its first stage (see POSE_WORKFLOW_PIPELINE). struct() (no fields) otherwise.
%
% See also: PRESTUS_PIPELINE, UNCERTAINTY_PIPELINE, LOAD_PARAMETERS, PATH_LOG_SETUP

    arguments
        parameters                    % struct; a subject_id here is the pre-v0.6 call form
        options = struct()
        legacy_options = []           % options in the pre-v0.6 call form
    end
    % Calls and parameter names of earlier versions (warns; see LEGACY_BRIDGE_ENTRY)
    [parameters, options] = legacy_bridge_entry('prestus_pipeline_start', parameters, options, legacy_options);

    jobs = struct();
    if ~isfield(parameters, 'subject_id')
        error('parameters.subject_id must be set before calling prestus_pipeline_start.');
    end

    % A sequential chain hands the thermal end state to the next run as T1w-space
    % NIfTI maps, which only the NIfTI stage writes. Enable that stage for the base run.
    if isfield(options, 'sequential_configs')
        parameters.modules.run_nifti_creation = 1;
    end

    % Ensure helper functions are accessible
    helpers_path = fileparts(mfilename('fullpath'));
    if ~contains(path, helpers_path)
        addpath(helpers_path);
    end
    telemetry_path = fullfile(helpers_path, '..', 'telemetry');
    if ~contains(path, telemetry_path)
        addpath(telemetry_path);
    end

    % Prompt for telemetry consent before any dispatch (interactive context).
    % prestus_pipeline retains the call as a fallback for direct invocations.
    telemetry_setup();

    % ========== PLATFORM SELECTION ==========
    if ~isfield(parameters, 'platform') || strcmp(parameters.platform, 'auto')
        platform = hpc_detect_system();
        parameters.platform = platform;
        fprintf('➤ auto-detected: %s\n', upper(platform));
    else
        platform = parameters.platform;
        fprintf('➤ deploying: %s\n', upper(platform));
    end

    % Before submitting, check the tools the requested stages need that can be
    % checked from this node (shared files, scheduler). The job checks the GPU
    % itself at the start of PRESTUS_PIPELINE. On 'matlab', PRESTUS_PIPELINE
    % runs the full check.
    if ~strcmp(platform, 'matlab')
        check_tool_availability(parameters, Context="submit");
        % Settings that a late stage reads (thermal timing, ISPPA baseline,
        % output folder) are checked here too, before the job queues.
        check_run_settings(parameters, Context="submit");
    end

    % ========== DISPATCH EXECUTION ==========
    switch parameters.platform
        case 'matlab'
            fprintf('🖥️  Running in MATLAB\n\n');
            % Same precedence as HPC: uncertainty is the outer mode and nests
            % an async or multi-ISPPA run inside each variant.
            if is_uncertainty_mode(parameters)
                jobs = uncertainty_pipeline(parameters, options);
            elseif is_pose_workflow_mode(parameters)
                pose_workflow_pipeline(parameters, options);
            elseif is_async_mode(parameters)
                async_transducer_pipeline(parameters, options);
            elseif is_multi_isppa_mode(parameters)
                multi_isppa_pipeline(parameters, options);
            else
                prestus_pipeline(parameters, options);
            end
            job_id = [];

        case {'auto', 'slurm', 'qsub'}
            % ========== HPC EXECUTION ==========
            % Intercept uncertainty mode before single-job submission:
            % uncertainty_pipeline manages its own multi-stage job graph.
            if is_uncertainty_mode(parameters)
                jobs = uncertainty_pipeline(parameters, options);
                job_id = [];
                return;
            end

            % Intercept the pose workflow (search -> verification -> final run);
            % its follow-up jobs carry state.pose_workflow and are submitted
            % as ordinary jobs (PRESTUS_PIPELINE runs their stage).
            if is_pose_workflow_mode(parameters) && ...
                    ~(isfield(parameters, 'state') && isfield(parameters.state, 'pose_workflow'))
                jobs = pose_workflow_pipeline(parameters, options);
                job_id = [];
                return;
            end

            % Intercept async multi-transducer mode: each transducer gets its
            % own acoustic job; combine and thermal stages follow with
            % scheduler dependencies.
            if is_async_mode(parameters)
                jobs = async_transducer_pipeline(parameters, options);
                job_id = [];
                return;
            end

            % Intercept multi-ISPPA mode before single-job submission:
            % multi_isppa_pipeline manages its own multi-stage job graph.
            if is_multi_isppa_mode(parameters)
                multi_isppa_pipeline(parameters, options);
                job_id = [];
                return;
            end
            parameters = hpc_validate_parameters(parameters, platform);
            [log_dir, prestus_path, temp_data_path, temp_m_path, temp_m_file] = ...
                hpc_setup_temp_files(parameters);

            % Fix the pipeline log path now, so the post-job report can read
            % the job's [memory]/[memory_bb] lines from it.
            if ~isfield(parameters.io, 'log_file') || isempty(parameters.io.log_file)
                parameters.io.log_file = default_log_file(parameters, ...
                    fullfile(get_output_dir(parameters), 'log'));
            end

            % Create job files
            save(temp_data_path, 'parameters');

            % Generate MATLAB call
            fid = fopen(temp_m_path, 'w+');
            fprintf(fid, 'load(''%s'');\n', matlab_escape_quotes(temp_data_path));
            % Bootstrap safe_addpath, then use it to add all PRESTUS paths
            % without including hidden directories (e.g. .claude worktrees).
            fprintf(fid, 'addpath(''%s'');\n', matlab_escape_quotes(fullfile(prestus_path, 'functions', 'helper')));
            fprintf(fid, 'safe_addpath(''%s'');\n', matlab_escape_quotes(fullfile(prestus_path, 'functions')));
            fprintf(fid, 'safe_addpath(''%s'');\n', matlab_escape_quotes(fullfile(prestus_path, 'external')));
            if isfield(options, 'sequential_configs')
                save(temp_data_path, 'options', '-append');
                fprintf(fid, 'prestus_pipeline(parameters, options);\n');
            else
                fprintf(fid, 'prestus_pipeline(parameters);\n');
            end
            fprintf(fid, 'delete(''%s'');\n', matlab_escape_quotes(temp_data_path));
            fprintf(fid, 'delete(''%s'');\n', matlab_escape_quotes(temp_m_path));
            fclose(fid);

            % Submit job
            [job_id, parameters] = hpc_submit_job(platform, temp_m_file, parameters, log_dir);

            % Optional wait
            if isfield(parameters.hpc, 'wait_for_job') && parameters.hpc.wait_for_job
                fprintf('⏳ Waiting for job completion...\n');
                fprintf('═══════════════════════════════\n');
                hpc_wait_for_completion(job_id, platform, parameters.hpc.max_wait_checks, parameters, log_dir);
            else
                fprintf('➡️  Continuing in MATLAB ...\n\n');
                hpc_submit_report_job(job_id, platform, parameters, log_dir, prestus_path);
            end
            
            % job_id is already set by hpc_submit_job above

        otherwise
            error('Unknown platform: %s. Use ''matlab'', ''slurm'', ''qsub'', or ''auto''.', ...
                parameters.platform);
    end
end

function tf = is_uncertainty_mode(parameters)
    tf = isfield(parameters, 'simulation') && isfield(parameters.simulation, 'uncertainty') && ...
         logical(parameters.simulation.uncertainty);
end
