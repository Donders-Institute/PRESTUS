function convert_final_to_MNI_simnibs(path_to_input_img, m2m_folder, path_to_output_img, parameters, options)
% CONVERT_FINAL_TO_MNI_SIMNIBS  Transform one or more images to MNI space
%
% Warps NIfTI image(s) from subject-specific (T1 conform) space to MNI space
% using either the SimNIBS subject2mni CLI tool or a native MATLAB
% implementation selected via options.method (default: 'simnibs').
%
% Native method ('native'):
%   Reads MNI2Conform_nonl.nii.gz from the m2m toMNI folder directly.
%   The field stores absolute world coordinates (mm) in subject conform
%   space for every voxel of the warp grid. The warp is loaded once and
%   reused across all images in a batch. Out-of-FOV voxels (outside the
%   warp grid or input image) are set to 0, then FillValues are applied.
%   Uses griddedInterpolant (base MATLAB, no toolbox required).
%   Equivalent to SimNIBS nonl transformation at order 0 (nearest) or 1
%   (linear); higher orders are not supported and silently fall back to 1.
%
%   Set parameters.analysis.mni_warp_method = 'native' to activate the
%   native path globally; PRESTUS callers propagate this via options.method.
%
% SimNIBS method ('simnibs'):
%   Calls the subject2mni CLI, with LD_LIBRARY_PATH prefixed by
%   hpc.ld_library_path or else the install's libraries (SIMNIBS_ENV_OVERRIDES). Because SimNIBS
%   appends '_MNI' to the output filename, each result is renamed to the
%   requested path. Up to options.MaxParallel conversions run at once (one
%   subject2mni process per volume, as v0.6.1 did); each is waited for, and
%   its exit status and output file are checked: any failure raises
%   PRESTUS:MNIConversionFailed listing the volumes and subject2mni output.
%
% Use as:
%   convert_final_to_MNI_simnibs(path_to_input_img, m2m_folder, path_to_output_img, parameters)
%   convert_final_to_MNI_simnibs({in1,in2,...}, m2m_folder, {out1,out2,...}, parameters)
%   convert_final_to_MNI_simnibs(..., 'interpolation_order', 0)
%   convert_final_to_MNI_simnibs(..., 'FillValues', vals)
%   convert_final_to_MNI_simnibs(..., 'method', 'native')
%
% Input:
%   path_to_input_img  - path or cell array of paths to input NIfTI(s) in subject space
%   m2m_folder         - path to SimNIBS m2m folder (must contain toMNI subdirectory)
%   path_to_output_img - desired output path(s) in MNI space (.nii.gz)
%   parameters         - PRESTUS config; used by SimNIBS method for
%                        startup.simnibs_bin_path and hpc.ld_library_path
%   options.interpolation_order - 0=nearest, 1=linear (default: 1); a scalar,
%                        or one value per input (maps and masks in one batch)
%   options.FillValues - scalar or vector (one per input) fill value for
%                        out-of-FOV voxels (default: [] = no fill)
%   options.method     - 'simnibs' (default) or 'native'
%   options.MaxParallel - SimNIBS method: subject2mni processes at once
%                        (default: the job's CPUs, SLURM_CPUS_PER_TASK, else
%                        the machine's cores; at most 8). 1 = one at a time.
%
% See also: SIMULATION_NIFTI, SUBJECT2MNI_COORDS_LDFIX

    arguments
        path_to_input_img
        m2m_folder          string
        path_to_output_img
        parameters          struct  = struct()
        options.interpolation_order = 1
        options.FillValues          = []
        options.method      string  = 'simnibs'
        options.MaxParallel double  = []
    end

    % Normalise scalar inputs to cell arrays so the rest of the code is uniform
    if ischar(path_to_input_img) || isstring(path_to_input_img)
        input_list  = {char(path_to_input_img)};
        output_list = {char(path_to_output_img)};
    else
        input_list  = path_to_input_img;
        output_list = path_to_output_img;
    end
    n = numel(input_list);
    if ~(isscalar(options.interpolation_order) || numel(options.interpolation_order) == n)
        error('PRESTUS:BadInterpolationOrder', ...
            'interpolation_order must be a scalar or have one value per input (%d).', n);
    end

    switch lower(options.method)
        case 'native'
            convert_native(input_list, output_list, n, m2m_folder, options);
        case 'simnibs'
            convert_simnibs(input_list, output_list, n, m2m_folder, parameters, options);
        otherwise
            error('PRESTUS:BadMethod', ...
                'convert_final_to_MNI_simnibs: unknown method ''%s''. Use ''simnibs'' or ''native''.', ...
                options.method);
    end
end

% -------------------------------------------------------------------------
function convert_simnibs(input_list, output_list, n, m2m_folder, parameters, options)
    % run_command's Env option sets LD_LIBRARY_PATH natively on the child
    % process -- no `export ...;` shell syntax needed at all.
    % (hpc.ld_library_path, else the selected install's libraries: SIMNIBS_ENV_OVERRIDES)
    env_overrides = simnibs_env_overrides(parameters);
    subject2mni_bin = fullfile(parameters.startup.simnibs_bin_path, 'subject2mni');

    % SimNIBS always appends '_MNI' to the output stem. Each call writes to a
    % unique temporary stem next to the output and renames the finished file
    % onto it, so runs converting the same volume at the same time (e.g. two
    % runs of one subject sharing <seg>/../mni) cannot overwrite or half-read
    % each other's file.
    tag = sprintf('_tmp%s', strrep(char(java.util.UUID.randomUUID()), '-', ''));
    tmp_list = cell(1, n);
    simnibs_names = cell(1, n);
    for k = 1:n
        tmp_list{k} = strrep(output_list{k}, '.nii.gz', [tag '.nii.gz']);
        simnibs_names{k} = strrep(tmp_list{k}, '.nii.gz', '_MNI.nii.gz');
    end

    % Up to MaxParallel conversions at once; each is waited for and checked,
    % so a missing volume raises an error. run_command invokes subject2mni
    % directly via argv, so input/output/m2m paths reach the process as
    % literal arguments.
    orders = options.interpolation_order;
    if isscalar(orders); orders = repmat(orders, 1, n); end
    n_par = mni_max_parallel(options.MaxParallel, n);
    failed = {};
    for first = 1:n_par:n
        batch = first:min(first + n_par - 1, n);
        procs = cell(1, numel(batch));
        logs  = cell(1, numel(batch));
        start_status = zeros(1, numel(batch));
        start_out    = cell(1, numel(batch));
        for b = 1:numel(batch)
            k = batch(b);
            logs{b} = [tempname() '_subject2mni.log'];
            [start_status(b), start_out{b}, procs{b}] = run_command({subject2mni_bin, ...
                '--in', input_list{k}, '--out', tmp_list{k}, '--m2mpath', m2m_folder, ...
                '--interpolation_order', num2str(orders(k))}, ...
                'Env', env_overrides, 'Background', true, 'OutputFile', logs{b});
        end
        for b = 1:numel(batch)
            k = batch(b);
            if isempty(procs{b})            % could not start (status 127)
                status = start_status(b);
                cmdout = start_out{b};
            else
                status = double(procs{b}.waitFor());
                cmdout = '';
                if isfile(logs{b}); cmdout = fileread(logs{b}); end
            end
            if isfile(logs{b}); delete(logs{b}); end
            if status ~= 0 || ~isfile(simnibs_names{k})
                failed{end+1} = sprintf('%s (exit %d): %s', input_list{k}, status, ...
                    strtrim(char(cmdout))); %#ok<AGROW>
            end
        end
    end
    if ~isempty(failed)
        for k = 1:n
            if isfile(simnibs_names{k}); delete(simnibs_names{k}); end
        end
        error('PRESTUS:MNIConversionFailed', ...
            'subject2mni failed for %d of %d volumes:\n  %s', numel(failed), n, ...
            strjoin(failed, sprintf('\n  ')));
    end

    % Post-hoc fill (SimNIBS writes 0 for out-of-FOV voxels) on the temporary
    % file, then one rename onto the output (atomic on the same file system)
    apply_fill_values(simnibs_names, n, options.FillValues);
    for k = 1:n
        movefile(simnibs_names{k}, output_list{k}, 'f');
    end
end

% -------------------------------------------------------------------------
function convert_native(input_list, output_list, n, m2m_folder, options)
% Native MATLAB nonlinear warp using MNI2Conform_nonl.nii.gz.
%
% MNI2Conform_nonl stores absolute world coordinates (mm) in subject
% conform space for each voxel of the warp grid (pull convention).
% Algorithm per output voxel:
%   MNI vox → MNI world (ref affine)
%   → warp-field vox (inv warp affine)
%   → interpolate warp → subject world coords
%   → subject vox (inv input affine)
%   → interpolate input image

    % --- Load warp field (shared across all images) ---
    warp_info = niftiinfo(fullfile(m2m_folder, 'toMNI', 'MNI2Conform_nonl.nii.gz'));
    warp_data = single(niftiread(warp_info));   % [Wx Wy Wz 3], subject world coords (mm)
    % niftiinfo's Transform.T maps 0-based voxel indices to world; the
    % 1-based MATLAB grids below are shifted by one on the way in and out.
    warp_A    = warp_info.Transform.T';         % 4×4: warp vox (0-based) → world

    % --- Reference output space: final_tissues_MNI defines the MNI grid ---
    ref_info = niftiinfo(fullfile(m2m_folder, 'toMNI', 'final_tissues_MNI.nii.gz'));
    ref_A    = ref_info.Transform.T';           % 4×4: MNI vox (0-based) → MNI world
    ref_dims = ref_info.ImageSize(1:3);

    % --- Build subject-world-coordinate lookup for every MNI output voxel ---
    [xi, yi, zi] = ndgrid(1:ref_dims(1), 1:ref_dims(2), 1:ref_dims(3));
    N = numel(xi);

    % MNI vox → MNI world
    mni_h = [xi(:)' - 1; yi(:)' - 1; zi(:)' - 1; ones(1, N, 'single')];
    clear xi yi zi
    mni_world = ref_A * double(mni_h);
    clear mni_h

    % MNI world → warp-field vox
    warp_vox = warp_A \ mni_world;             % 4×N, 0-based
    warp_vox(1:3, :) = warp_vox(1:3, :) + 1;
    clear mni_world

    % Interpolate warp field → subject world coords (NaN outside warp FOV)
    Wd  = size(warp_data, [1 2 3]);
    qx  = reshape(warp_vox(1,:), ref_dims);
    qy  = reshape(warp_vox(2,:), ref_dims);
    qz  = reshape(warp_vox(3,:), ref_dims);
    clear warp_vox

    subj_world = zeros([ref_dims, 3], 'single');
    for c = 1:3
        Fw = griddedInterpolant({1:Wd(1), 1:Wd(2), 1:Wd(3)}, ...
            warp_data(:,:,:,c), 'linear', 'none');
        subj_world(:,:,:,c) = Fw(qx, qy, qz);
    end
    clear warp_data qx qy qz Fw

    % Flatten for reuse across images; rows are [x;y;z;1] per MNI voxel
    sw_h = [reshape(subj_world, [], 3)'; ones(1, N)];   % 4×N (NaN where outside warp)
    clear subj_world

    % Clamp interpolation order: griddedInterpolant supports 0 (nearest) or 1 (linear)
    orders = options.interpolation_order;
    if isscalar(orders); orders = repmat(orders, 1, n); end

    % --- Process each image ---
    for k = 1:n
        if orders(k) == 0
            interp_method = 'nearest';
        else
            interp_method = 'linear';
        end
        % temporary unzip next to the output: the input may sit in a read-only m2m folder
        restore = set_writable_tmpdir(output_list{k});
        in_info = niftiinfo(input_list{k});
        in_data = single(niftiread(in_info));
        in_A    = in_info.Transform.T';
        in_dims = in_info.ImageSize(1:3);

        % Subject world → input voxel coords
        in_vox = in_A \ sw_h;                  % 4×N, 0-based
        in_vox(1:3, :) = in_vox(1:3, :) + 1;

        px = reshape(in_vox(1,:), ref_dims);
        py = reshape(in_vox(2,:), ref_dims);
        pz = reshape(in_vox(3,:), ref_dims);

        % Interpolate; griddedInterpolant returns NaN for out-of-bounds queries
        Fi      = griddedInterpolant({1:in_dims(1), 1:in_dims(2), 1:in_dims(3)}, ...
                    in_data, interp_method, 'none');
        out_vol = Fi(px, py, pz);
        out_vol(isnan(out_vol)) = 0;            % match SimNIBS zero-fill convention

        % Round before cast for integer output types to avoid truncation artefacts
        src_dtype = in_info.Datatype;
        if ~isfloat(cast(0, src_dtype))
            out_vol = round(out_vol);
        end
        out_vol = cast(out_vol, src_dtype);

        % Write using ref-space header with input datatype
        out_info             = ref_info;
        out_info.Datatype    = src_dtype;
        out_info.BitsPerPixel = in_info.BitsPerPixel;
        niftiwrite(out_vol, strrep(output_list{k}, '.nii.gz', ''), out_info, 'Compressed', true);
        restore();
    end

    apply_fill_values(output_list, n, options.FillValues);
end

% -------------------------------------------------------------------------
function apply_fill_values(output_list, n, fill_values)
    if isempty(fill_values)
        return
    end
    fills = fill_values;
    if isscalar(fills)
        fills = repmat(fills, 1, n);
    end
    for k = 1:n
        fv = fills(k);
        if fv == 0 || ~isfile(output_list{k})
            continue
        end
        restore = set_writable_tmpdir(output_list{k});
        info = niftiinfo(output_list{k});
        vol  = niftiread(info);
        vol(vol == 0) = cast(fv, class(vol));
        niftiwrite(vol, strrep(output_list{k}, '.nii.gz', ''), info, 'Compressed', true);
        restore();
    end
end

% -------------------------------------------------------------------------
function restore_fn = set_writable_tmpdir(ref_file)
% Point TMPDIR at the directory containing ref_file (when it exists) so that
% niftiinfo can unzip .nii.gz files even when the system tempdir is not
% writable (e.g. HPC).
    prev = getenv('TMPDIR');
    candidate = fileparts(ref_file);
    if ~isempty(candidate) && isfolder(candidate)
        setenv('TMPDIR', candidate);
    end
    restore_fn = @() setenv('TMPDIR', prev);
end

% -------------------------------------------------------------------------
function n_par = mni_max_parallel(requested, n)
% Number of subject2mni processes to run at once: the request, else the
% job's CPUs (SLURM_CPUS_PER_TASK), else the machine's cores; 1..min(8, n).
    if ~isempty(requested)
        n_par = requested;
    else
        n_par = str2double(getenv('SLURM_CPUS_PER_TASK'));
        if ~isfinite(n_par)
            n_par = feature('numcores');
        end
        n_par = min(n_par, 8);
    end
    n_par = max(1, min(floor(n_par), n));
end
