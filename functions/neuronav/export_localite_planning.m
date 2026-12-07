function files = export_localite_planning(parameters, opts)
% EXPORT_LOCALITE_PLANNING  Localite planning T1 and the planned positions in its coordinates
%
% With placement.save_localite_t1, writes to io.dir_localite_export
% (<path.localite_export>/sub-XXX/), for every placement.mode:
%
%   sub-XXX_T1_forneuronav.nii(.gz)
%       The SimNIBS m2m T1, reoriented to RAS+ with a diagonal, zero-origin
%       affine (CANONICAL_AFFINE_TRANSFORM), for loading into Localite.
%       An existing image is kept, since it may already be loaded in
%       Localite, unless io.overwrite_files is 'always' or 'force'.
%   sub-XXX_placement<affix>_localite.tsv            (Positions = true)
%       One row per transducer and point: trans_pos (bowl apex) and
%       focus_pos in planning-image mm (GRID_TO_LOCALITE_MM), with the
%       1-based T1 voxel indices and subject RAS+ mm. Rewritten on every
%       call, so it always holds the current placement.
%
% Positions are 1-based voxel indices of the T1 that placement used
% (path.anat / path.t1_pattern). They are converted with the m2m T1 header,
% which SimNIBS writes on the same voxel grid; when the two T1s differ in
% grid size or voxel axis order, the positions are not written (warning).
% The table holds points, not a Localite instrument pose: the pose also
% depends on the tracker-to-bowl offset of the instrument.
%
% Never errors: anything that cannot be written is reported as a warning.
%
% Use as:
%   files = export_localite_planning(parameters)
%   files = export_localite_planning(parameters, Positions=false)
%
% Input:
%   parameters - PRESTUS parameters after PATH_LOG_SETUP (io.dir_localite_export);
%                for Positions, after placement (transducer(i).trans_pos /
%                focus_pos as 1-based T1 voxels)
%   opts.Positions - write the position table (default true)
%
% Output:
%   files - cell array of written paths
%
% See also: CANONICAL_AFFINE_TRANSFORM, GRID_TO_LOCALITE_MM,
%           PREPROC_TRANSDUCER_PLACEMENT, EXPORT_PLACEMENT

arguments
    parameters (1,1) struct
    opts.Positions (1,1) logical = true
end

    files = {};
    if ~logical(get_field(parameters, {'placement', 'save_localite_t1'}, false))
        return
    end
    out_dir = char(string(get_field(parameters, {'io', 'dir_localite_export'}, '')));
    if isempty(out_dir)
        warning('prestus:localite:noExportFolder', ...
            ['placement.save_localite_t1 is on but path.localite_export is empty: ' ...
             'no Localite planning image is written.']);
        return
    end

    sub_str = sprintf('sub-%03d', parameters.subject_id);
    m2m_t1 = fullfile(char(string(get_field(parameters, {'path', 'seg'}, ''))), ...
        ['m2m_' sub_str], 'T1.nii.gz');
    if ~isfile(m2m_t1)
        warning('prestus:localite:noT1', ...
            'Localite planning image skipped: the SimNIBS T1 %s does not exist (run the segmentation first).', m2m_t1);
        return
    end
    if ~isfolder(out_dir)
        mkdir(out_dir);
    end

    %% Planning image
    planning = fullfile(out_dir, [sub_str '_T1_forneuronav.nii']);
    overwrite = any(strcmp(char(string(get_field(parameters, {'io', 'overwrite_files'}, 'never'))), ...
        {'always', 'force'}));
    if ~isfile(planning) || overwrite
        try
            canonical_affine_transform(m2m_t1, planning);
            files{end+1} = planning;
            fprintf('Localite planning T1 (%s) → %s\n', sub_str, planning);
        catch ME
            warning('prestus:localite:imageFailed', 'Localite planning image failed: %s', ME.message);
            return
        end
    else
        fprintf('[localite] Planning T1 exists, kept: %s\n', planning);
    end

    %% Planned positions in planning-image mm
    if ~opts.Positions || ~isfield(parameters, 'transducer') || isempty(parameters.transducer)
        return
    end
    try
        hdr = niftiinfo(m2m_t1);
        check_same_grid(parameters, hdr);
        affix = char(string(get_field(parameters, {'io', 'output_affix'}, '')));
        rows = cell(0, 11);
        points = {'trans_pos', 'transducer'; 'focus_pos', 'focus'};
        for ti = 1:numel(parameters.transducer)
            tr = parameters.transducer(ti);
            for p = 1:size(points, 1)
                if ~isfield(tr, points{p, 1}) || numel(tr.(points{p, 1})) ~= 3
                    continue
                end
                vox = double(tr.(points{p, 1})(:)');
                loc = grid_to_localite_mm(vox, hdr);
                ras = [vox - 1, 1] * hdr.Transform.T;
                rows(end+1, :) = [{ti, points{p, 2}}, num2cell(loc), num2cell(vox), ...
                    num2cell(round(ras(1:3), 2))]; %#ok<AGROW>
            end
        end
        if isempty(rows)
            return
        end
        tbl = cell2table(rows, 'VariableNames', {'transducer', 'point', ...
            'localite_x_mm', 'localite_y_mm', 'localite_z_mm', ...
            'voxel_x', 'voxel_y', 'voxel_z', 'ras_x_mm', 'ras_y_mm', 'ras_z_mm'});
        tsv = fullfile(out_dir, sprintf('%s_placement%s_localite.tsv', sub_str, affix));
        writetable(tbl, tsv, 'FileType', 'text', 'Delimiter', 'tab');
        files{end+1} = tsv;
        fprintf('Localite planning positions (%s) → %s\n', sub_str, tsv);
    catch ME
        warning('prestus:localite:positionsFailed', 'Localite planning positions not written: %s', ME.message);
    end
end

function check_same_grid(parameters, hdr)
% Placement positions index the T1 at path.anat; the planning image is built
% from the m2m T1. Both must share the voxel grid and the RAS+ axis order.
    t1_file = fullfile(char(string(get_field(parameters, {'path', 'anat'}, ''))), ...
        sprintf(char(string(get_field(parameters, {'path', 't1_pattern'}, ''))), parameters.subject_id));
    if ~isfile(t1_file)
        return   % nothing to compare with: positions are taken as m2m T1 voxels
    end
    hdr_t1 = niftiinfo(t1_file);
    [~, ~, map_m2m] = ensure_ras_plus(false(hdr.ImageSize(1:3)), hdr);
    [~, ~, map_t1]  = ensure_ras_plus(false(hdr_t1.ImageSize(1:3)), hdr_t1);
    if ~isequal(hdr.ImageSize(1:3), hdr_t1.ImageSize(1:3)) || ...
            max(abs(hdr.PixelDimensions(1:3) - hdr_t1.PixelDimensions(1:3))) > 1e-3 || ...
            ~isequal(round(map_m2m), round(map_t1))
        error(['the T1 used for placement (%s) and the SimNIBS T1 differ in grid or axis order, ' ...
               'so its voxel positions do not index the planning image'], t1_file);
    end
end
