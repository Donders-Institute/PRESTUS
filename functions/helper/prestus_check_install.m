function checks = prestus_check_install(options)
% PRESTUS_CHECK_INSTALL  Report what a PRESTUS installation has and what it lacks
%
% Checks the parts PRESTUS needs for every simulation (MATLAB, Java, the
% PRESTUS path, the required submodules) and the optional ones (SimNIBS for
% head simulations, a GPU, k-Wave C++ binaries, the Nexus Python, and the
% environments of BabelBrain, jwave, PlanTUS and TUS_entry), and prints one
% line per check with how to fix what is missing. Needs no config;
% CHECK_TOOL_AVAILABILITY checks a loaded config before a run.
%
% Each optional environment is taken from its config key when Config sets
% it, else looked for among the conda environments (by the name its
% environment file declares; PlanTUS: the SimNIBS installs found), resolved
% as the run resolves it, and asked whether the packages the run imports are
% installed (one Python or Rscript start per environment). An environment
% found but not set in Config lists the config lines that select it.
%
% Use as:
%   prestus_check_install()
%   checks = prestus_check_install(Quiet=true)
%   prestus_check_install(Config=load_parameters('config_study.yaml', folder))
%
% Name-value options:
%   Quiet        - (1,1) logical, do not print the report (default false)
%   Nexus        - (1,1) logical, look for a Python that starts the Nexus; this
%                  starts Python once per candidate (default true)
%   Environments - (1,1) logical, check the optional BabelBrain, jwave, PlanTUS
%                  and TUS_entry environments (default true)
%   Config       - (1,1) struct, a loaded config whose environment keys are
%                  checked instead of searching (default: none)
%   EnvDirs      - cell of environment folders to search instead of the conda
%                  environments of this computer (CONDA_ENV_DIRS); for tests
%
% Output:
%   checks - struct array with fields
%            .name      what was checked
%            .required  true if every simulation needs it
%            .ok        true if present
%            .detail    what was found
%            .fix       how to install it ('' when ok)
%            .submodule external/ folder of a missing required submodule,
%                       '' otherwise (PRESTUS_SETUP fetches these)
%            .config    cellstr of config lines ('key: value') that select a
%                       found environment not set in Config; {} otherwise
%
% See also: PRESTUS_SETUP, CHECK_TOOL_AVAILABILITY, FIND_NEXUS_PYTHON, CONDA_ENV_DIRS

arguments
    options.Quiet (1,1) logical = false
    options.Nexus (1,1) logical = true
    options.Environments (1,1) logical = true
    options.Config (1,1) struct = struct()
    options.EnvDirs = []
end

    root = get_prestus_path();
    checks = struct('name', {}, 'required', {}, 'ok', {}, 'detail', {}, ...
        'fix', {}, 'submodule', {}, 'config', {});

    % ---- required ----
    rel = version('-release');
    checks(end + 1) = make('MATLAB', true, true, ['R' rel], '');
    if ~strcmp(rel, '2023b')
        checks(end).detail = sprintf('R%s (PRESTUS is tested on R2023b)', rel);
    end

    checks(end + 1) = make('Java (JVM)', true, usejava('jvm'), 'MATLAB''s Java', ...
        'Start MATLAB without -nojvm; the YAML loader and external commands need Java.');

    where = which('load_parameters');
    on_path = startsWith(where, fullfile(root, 'functions'));
    detail = root;
    if ~on_path && ~isempty(where)
        detail = sprintf('another copy comes first: %s', where);
    elseif ~on_path
        detail = 'not on the MATLAB path';
    end
    checks(end + 1) = make('PRESTUS on path', true, on_path, detail, ...
        sprintf('Run prestus_setup in %s.', root));

    subs = required_submodules();
    for k = 1:size(subs, 1)
        ok = isfile(fullfile(root, 'external', subs{k, 2}));
        chk = make(subs{k, 1}, true, ok, ['external/' subs{k, 3}], ...
            sprintf(['Run prestus_setup (fetches it with git), or download %s ' ...
                     'into external/%s.'], subs{k, 4}, subs{k, 3}));
        if ~ok
            chk.detail = sprintf('external/%s is empty', subs{k, 3});
            chk.submodule = ['external/' subs{k, 3}];
        end
        checks(end + 1) = chk; %#ok<AGROW>
    end

    % ---- optional ----
    bins = simnibs_bins();
    if isempty(bins)
        checks(end + 1) = make('SimNIBS 4 (head simulations)', false, false, ...
            'no charm found', ['Install SimNIBS 4 (doc_installation.md#install-simnibs), ' ...
            'then set startup.simnibs_bin_path to its bin folder.']);
    else
        checks(end + 1) = make('SimNIBS 4 (head simulations)', false, true, ...
            sprintf('charm in %s; set startup.simnibs_bin_path: ''%s''', ...
            strjoin(bins, ', '), bins{1}), '');
    end

    [n_gpu, gpu_detail] = gpu_info();
    checks(end + 1) = make('Nvidia GPU (matlab_gpu, cpp_gpu)', false, n_gpu > 0, ...
        gpu_detail, 'Simulations run on the CPU (code_type matlab_cpu) without one.');

    bin_dir = fullfile(root, 'external', 'k-wave', 'k-Wave', 'binaries');
    names = {'kspaceFirstOrder-OMP', 'kspaceFirstOrder-CUDA', 'kspaceFirstOrder-MLX'};
    found = names(cellfun(@(n) isfile(fullfile(bin_dir, n)) || ...
        isfile(fullfile(bin_dir, [n '.exe'])), names));
    detail = 'none';
    if ~isempty(found)
        detail = strjoin(found, ', ');
    end
    checks(end + 1) = make('k-Wave C++ binaries (cpp_* code types)', false, ...
        ~isempty(found), detail, 'Only for code_type cpp_cpu/cpp_gpu/cpp_mlx: see doc_kwave.md.');

    if options.Nexus
        python = find_nexus_python();
        detail = python;
        if isempty(python)
            detail = 'no Python with PyQt6 found';
        end
        if ispc
            fix = sprintf('Run %s once.', fullfile(root, 'nexus', 'install.bat'));
        else
            fix = sprintf('Run  bash %s  once.', fullfile(root, 'nexus', 'install.sh'));
        end
        checks(end + 1) = make('PRESTUS Nexus', false, ~isempty(python), detail, fix);
    end

    if options.Environments
        if iscell(options.EnvDirs)
            env_dirs = options.EnvDirs;
            charm_bins = bins_with_charm(env_dirs);
        else
            env_dirs = conda_env_dirs();
            charm_bins = bins;
        end
        cfg = options.Config;
        checks = [checks, check_babelbrain(root, cfg, env_dirs), check_jwave(cfg, env_dirs, false)];
        % jax has no CUDA build for macOS: a GPU environment only where one can exist or is set
        if ~ismac || ~isempty(get_field(cfg, {'jwave', 'python_env_gpu'}, ''))
            checks = [checks, check_jwave(cfg, env_dirs, true)];
        end
        checks = [checks, check_plantus(root, cfg, charm_bins), check_tus_entry(cfg, env_dirs)];
    end

    if ~options.Quiet
        print_report(checks, root);
    end
    if nargout == 0
        clear checks
    end
end

function subs = required_submodules()
% {name, file inside external/, folder in external/, source}
    subs = {
        'k-Wave',       fullfile('k-wave', 'k-Wave', 'kspaceFirstOrder3D.m'), 'k-wave', ...
                        'https://github.com/ucl-bug/k-wave (v1.4.1)'
        'export_fig',   fullfile('export_fig', 'export_fig.m'),     'export_fig', ...
                        'https://github.com/altmany/export_fig'
        'FEX-minimize', fullfile('FEX-minimize', 'minimize.m'),     'FEX-minimize', ...
                        'https://github.com/rodyo/FEX-minimize'
        'xml2struct',   fullfile('xml2struct', 'xml2struct.m'),     'xml2struct', ...
                        'https://github.com/joe-of-all-trades/xml2struct'
        };
end

function bins = simnibs_bins()
% Folders holding charm: PATH, conda environments and the SimNIBS
% installers' default folders (as candidate_bins in nexus/prestus_nexus/simnibs.py).
    home = char(java.lang.System.getProperty('user.home'));
    cands = strsplit(getenv('PATH'), pathsep);
    envs = conda_env_dirs();
    if ispc
        cands = [cands, cellfun(@(e) fullfile(e, 'Scripts'), envs, 'UniformOutput', false)];
        pats = {fullfile(home, 'SimNIBS*', 'bin'), ...
                fullfile(getenv('LOCALAPPDATA'), 'SimNIBS*', 'bin'), ...
                fullfile(getenv('PROGRAMFILES'), 'SimNIBS*', 'bin')};
        charm = {'charm.cmd', 'charm.exe', 'charm.bat', 'charm'};
    else
        cands = [cands, cellfun(@(e) fullfile(e, 'bin'), envs, 'UniformOutput', false)];
        pats = {fullfile(home, 'SimNIBS*', 'bin'), ...
                fullfile(home, 'Applications', 'SimNIBS*', 'bin'), ...
                '/Applications/SimNIBS*/bin', '/opt/SimNIBS*/bin', '/opt/simnibs*/bin', ...
                '/opt/simnibs/*/bin', '/opt/simnibs/*/*/bin', '/usr/local/SimNIBS*/bin'};
        charm = {'charm'};
    end
    for k = 1:numel(pats)
        hits = dir(fileparts(pats{k}));        % the SimNIBS* folders
        for j = 1:numel(hits)
            if hits(j).isdir && ~startsWith(hits(j).name, '.')
                cands{end + 1} = fullfile(hits(j).folder, hits(j).name, 'bin'); %#ok<AGROW>
            end
        end
    end
    has_charm = @(d) any(cellfun(@(c) isfile(fullfile(d, c)), charm));
    cands = cands(~cellfun(@isempty, cands));
    [~, keep] = unique(cands, 'stable');
    cands = cands(sort(keep));
    bins = cands(cellfun(has_charm, cands));
end

function [n, detail] = gpu_info()
    n = 0;
    if ~license('test', 'Distrib_Computing_Toolbox') || ~exist('gpuDeviceCount', 'file')
        detail = 'Parallel Computing Toolbox not available';
        return
    end
    try
        n = gpuDeviceCount('available');
    catch
        n = 0;
    end
    if n == 0
        detail = 'no supported GPU on this computer';
    else
        g = gpuDevice;
        detail = sprintf('%d available (%s)', n, g.Name);
    end
end

function c = make(name, required, ok, detail, fix)
    if ok
        fix = '';
    end
    c = struct('name', name, 'required', required, 'ok', logical(ok), ...
        'detail', detail, 'fix', fix, 'submodule', '', 'config', {{}});
end

function print_report(checks, root)
    fprintf('\nPRESTUS installation check (%s)\n\n', root);
    groups = {true, 'Required for every simulation'; false, 'Optional'};
    for g = 1:2
        fprintf('%s\n', groups{g, 2});
        sel = checks([checks.required] == groups{g, 1});
        for c = sel
            if c.ok
                mark = 'OK  ';
            elseif c.required
                mark = 'MISS';
            else
                mark = ' -  ';
            end
            fprintf('  [%s] %-40s %s\n', mark, c.name, c.detail);
            if ~isempty(c.fix)
                fprintf('         %s\n', c.fix);
            end
            if ~isempty(c.config)
                fprintf('         To use it, set in the config:  %s\n', strjoin(c.config, '   '));
            end
        end
        fprintf('\n');
    end
    missing = checks([checks.required] & ~[checks.ok]);
    if isempty(missing)
        fprintf('Everything a free-water simulation needs is installed.\n\n');
    else
        fprintf('%d required part(s) missing; see above.\n\n', numel(missing));
    end
end

% ---- optional environments ----------------------------------------------

function c = check_babelbrain(root, cfg, env_dirs)
% BabelBrain: babelbrain.python_env, resolved as BABELBRAIN_WRAPPER does
% (RESOLVE_PYTHON_ENV with 'python'); else the conda environments named in
% external/BabelBrain/environment_*.yml.
    bb_dir = fullfile(root, 'external', 'BabelBrain');
    ymls = dir(fullfile(bb_dir, 'environment_*.yml'));
    names = {};
    for k = 1:numel(ymls)
        tok = regexp(fileread(fullfile(ymls(k).folder, ymls(k).name)), ...
            '(?m)^name:\s*(\S+)', 'tokens', 'once');
        if ~isempty(tok)
            names{end + 1} = tok{1}; %#ok<AGROW>
        end
    end
    if ispc
        yml = 'environment_win-314-NoHash.yml';
    elseif ismac && strcmp(computer('arch'), 'maca64')
        yml = 'environment_mac_arm64-314.yml';
    elseif ismac
        yml = 'environment_mac_x64-314.yml';
    else
        yml = 'environment_linux.yml';
    end
    if isfile(fullfile(bb_dir, yml))
        fix = sprintf(['conda env create -f %s, then set babelbrain.python_env to that ' ...
            'environment (doc_babelbrain.md).'], fullfile(bb_dir, yml));
    else
        fix = sprintf(['git -C %s submodule update --init external/BabelBrain, then create ' ...
            'its environment (doc_babelbrain.md).'], root);
    end
    conf = char(get_field(cfg, {'babelbrain', 'python_env'}, ''));
    cands = env_candidates(env_dirs, unique(names), 'python', 'babelbrain.python_env');
    probe = @(py) probe_python(py, {'BabelViscoFDTD'});
    c = env_check('BabelBrain (acoustic/thermal backend)', 'babelbrain.python_env', ...
        conf, resolve_python_env(conf, 'python'), cands, probe, fix);
end

function c = check_jwave(cfg, env_dirs, gpu)
% jwave: jwave.python_env(_gpu), resolved as JWAVE_WRAPPER does (python3 in
% the environment root or bin/); else the environment doc_jwave.md creates.
    if gpu
        name = 'jwave, GPU environment (jwave backend)';
        key = 'jwave.python_env_gpu';
        env = 'jwave_env_gpu';
        jax = '"jax[cuda12]"';
    else
        name = 'jwave (jwave backend)';
        key = 'jwave.python_env';
        env = 'jwave_env';
        jax = '"jax[cpu]"';
    end
    fix = sprintf(['conda create -n %s python=3.11, then in it: pip install %s jwave h5py ' ...
        'numpy; set %s (doc_jwave.md).'], env, jax, key);
    conf = char(get_field(cfg, strsplit(key, '.'), ''));
    cands = env_candidates(env_dirs, {env}, 'python3', key);
    probe = @(py) probe_python(py, {'jwave', 'jax', 'h5py'});
    c = env_check(name, key, conf, resolve_python_env(conf, 'python3'), cands, probe, fix);
end

function c = check_plantus(root, cfg, charm_bins)
% PlanTUS: the code (placement.plantus.script_path, else the external/PlanTUS
% submodule) and the Python it runs in (PLANTUS_PYTHON_CANDIDATES), checked
% with plantus_common.check_dependencies as prestus_plantus_launcher.py does.
    name = 'PlanTUS (placement)';
    script = char(get_field(cfg, {'placement', 'plantus', 'script_path'}, ''));
    config = {};
    if isempty(script)
        script = fullfile(root, 'external', 'PlanTUS');
        config = {sprintf('placement.plantus.script_path: ''%s''', script)};
    end
    if ~isfile(fullfile(script, 'code', 'PlanTUS.py'))
        c = make(name, false, false, sprintf('no code/PlanTUS.py in %s', script), ...
            sprintf(['git -C %s submodule update --init external/PlanTUS, or set ' ...
                     'placement.plantus.script_path to a PlanTUS folder.'], root));
        return
    end
    probe = @(py) probe_plantus(py, root, script);
    pip_fix = @(py) sprintf(['%s -m pip install nilearn pyyaml h5py trimesh vtk pandas ' ...
        'potpourri3d (doc_installation.md#plantus-dependencies).'], py);
    if isunix && ~ismac
        fix = sprintf('bash %s (doc_installation.md#plantus-dependencies).', ...
            fullfile(root, 'examples', 'setup_PRESTUS_env.sh'));
    else
        fix = pip_fix('<SimNIBS python>');
    end

    env_path = char(get_field(cfg, {'placement', 'plantus', 'env_path'}, ''));
    simnibs_bin = char(get_field(cfg, {'startup', 'simnibs_bin_path'}, ''));
    if ~isempty(env_path) || ~isempty(simnibs_bin)
        % configured: the interpreter the run would use
        key = 'placement.plantus.env_path';
        conf = env_path;
        if isempty(env_path)
            key = 'startup.simnibs_bin_path';
            conf = simnibs_bin;
        end
        py = first_file(plantus_python_candidates(env_path, simnibs_bin));
        if ~isempty(py)
            fix = pip_fix(py);                  % the packages go into this interpreter
        end
        c = env_check(name, key, conf, py, struct('py', {}, 'where', {}, 'config', {}), probe, fix);
    else
        cands = struct('py', {}, 'where', {}, 'config', {});
        for k = 1:numel(charm_bins)
            py = first_file(plantus_python_candidates('', charm_bins{k}));
            if ~isempty(py)
                cands(end + 1) = struct('py', py, 'where', charm_bins{k}, 'config', ...
                    {{sprintf('startup.simnibs_bin_path: ''%s''', charm_bins{k})}}); %#ok<AGROW>
            end
        end
        if ~isempty(cands)
            fix = pip_fix(cands(1).py);
        end
        c = env_check(name, 'placement.plantus.env_path', '', '', cands, probe, fix);
    end
    if c.ok && ~isempty(config)
        c.config = [config, c.config];
    end
end

function c = check_tus_entry(cfg, env_dirs)
% TUS_entry: Rscript in placement.tus_entry.env_path (TUS_ENTRY_RSCRIPT_CANDIDATES),
% else in the 'tus_entry' environment of examples/environment_tus_entry.yml,
% with the R packages that file installs.
    root = get_prestus_path();
    fix = sprintf(['conda env create -f %s, then set placement.tus_entry.env_path to that ' ...
        'environment (doc_placement_tus_entry.md).'], ...
        fullfile(root, 'examples', 'environment_tus_entry.yml'));
    conf = char(get_field(cfg, {'placement', 'tus_entry', 'env_path'}, ''));
    cands = struct('py', {}, 'where', {}, 'config', {});
    for k = 1:numel(env_dirs)
        [~, nm] = fileparts(env_dirs{k});
        rs = first_file(tus_entry_rscript_candidates(env_dirs{k}));
        if strcmp(nm, 'tus_entry') && ~isempty(rs)
            cands(end + 1) = struct('py', rs, 'where', env_dirs{k}, 'config', ...
                {{sprintf('placement.tus_entry.env_path: ''%s''', env_dirs{k})}}); %#ok<AGROW>
        end
    end
    conf_bin = '';
    if ~isempty(conf)
        conf_bin = first_file(tus_entry_rscript_candidates(conf));
    end
    c = env_check('TUS_entry (placement)', 'placement.tus_entry.env_path', conf, conf_bin, ...
        cands, @probe_r, fix);
end

function c = env_check(name, key, conf, conf_exe, cands, probe, fix)
% One optional environment. conf: the configured key value ('' = unset);
% conf_exe: the interpreter it resolves to. cands: struct array of found
% environments (.py interpreter, .where folder, .config lines that select it).
    if ~isempty(conf)
        if isempty(conf_exe) || ~isfile(conf_exe)
            c = make(name, false, false, sprintf('%s = %s: no interpreter there', key, conf), fix);
            return
        end
        missing = probe(conf_exe);
        if isempty(missing)
            c = make(name, false, true, sprintf('%s (from %s)', conf_exe, key), '');
        else
            c = make(name, false, false, sprintf('%s lacks %s', conf_exe, missing), fix);
        end
        return
    end
    first_missing = '';
    for k = 1:numel(cands)
        missing = probe(cands(k).py);
        if isempty(missing)
            c = make(name, false, true, sprintf('found in %s; %s not set', cands(k).where, key), '');
            c.config = cands(k).config;
            return
        elseif isempty(first_missing)
            first_missing = sprintf('%s lacks %s', cands(k).where, missing);
        end
    end
    if isempty(first_missing)
        first_missing = 'not found';
    end
    c = make(name, false, false, first_missing, fix);
end

function cands = env_candidates(env_dirs, names, exe, key)
% Environments among env_dirs whose folder name is one of names, with their
% interpreter (RESOLVE_PYTHON_ENV) where it exists.
    cands = struct('py', {}, 'where', {}, 'config', {});
    for k = 1:numel(env_dirs)
        [~, nm] = fileparts(env_dirs{k});
        if any(strcmp(nm, names))
            py = resolve_python_env(env_dirs{k}, exe);
            if isfile(py)
                cands(end + 1) = struct('py', py, 'where', env_dirs{k}, 'config', ...
                    {{sprintf('%s: ''%s''', key, env_dirs{k})}}); %#ok<AGROW>
            end
        end
    end
end

function bins = bins_with_charm(env_dirs)
% The bin folders of env_dirs that hold charm (the SimNIBS search for EnvDirs).
    bins = {};
    for k = 1:numel(env_dirs)
        for sub = {'bin', 'Scripts'}
            d = fullfile(env_dirs{k}, sub{1});
            if any(cellfun(@(n) isfile(fullfile(d, n)), {'charm', 'charm.cmd', 'charm.exe'}))
                bins{end + 1} = d; %#ok<AGROW>
            end
        end
    end
end

function missing = probe_python(py, modules)
% '' when every module is installed in py (importlib.util.find_spec, no
% import), else the missing ones or why py did not run.
    code = sprintf(['import sys, importlib.util\n' ...
        'print("\\n".join(m for m in sys.argv[1:] if importlib.util.find_spec(m) is None))\n' ...
        'print("PRESTUS_PROBE_OK")']);
    [status, out] = run_probe([{py, '-c', code}, modules]);
    missing = probe_result(status, out);
end

function missing = probe_plantus(py, root, script)
% plantus_common.check_dependencies for the PlanTUS version in script, plus
% the simnibs package PlanTUS imports.
    code = sprintf(['import sys, importlib.util\n' ...
        'sys.path.insert(0, sys.argv[1])\n' ...
        'import plantus_common as pc\n' ...
        'missing = pc.check_dependencies(pc.plantus_major_version(sys.argv[2]))\n' ...
        'if importlib.util.find_spec("simnibs") is None: missing.append("Python module ''simnibs''")\n' ...
        'print("\\n".join(missing))\n' ...
        'print("PRESTUS_PROBE_OK")']);
    [status, out] = run_probe({py, '-c', code, fullfile(root, 'functions', 'neuronav'), script});
    missing = probe_result(status, out);
end

function missing = probe_r(rscript)
% The R packages of examples/environment_tus_entry.yml, with the environment's
% own R_HOME as POSITION_TRANSDUCER_TUS_ENTRY runs it.
    code = ['pk <- commandArgs(TRUE); ' ...
        'm <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]; ' ...
        'cat(m, sep = "\n"); cat("\nPRESTUS_PROBE_OK\n")'];
    opts = {};
    r_home = fullfile(fileparts(fileparts(rscript)), 'lib', 'R');
    if isfolder(r_home)
        opts = {'Env', struct('R_HOME', r_home)};
    end
    [status, out] = run_probe({rscript, '--vanilla', '-e', code, '--args', ...
        'oro.nifti', 'cowplot', 'cluster', 'lattice'}, opts{:});
    missing = probe_result(status, out);
end

function [status, out] = run_probe(argv, varargin)
% RUN_COMMAND that reports a program that cannot start (e.g. not executable)
% as a failed probe instead of an error.
    try
        [status, out] = run_command(argv, varargin{:});
    catch err
        status = -1;
        out = err.message;
    end
end

function missing = probe_result(status, out)
% Parse a probe's output: missing items one per line, then PRESTUS_PROBE_OK.
    lines = strtrim(splitlines(char(out)));
    done = find(strcmp(lines, 'PRESTUS_PROBE_OK'), 1);
    if status ~= 0 || isempty(done)
        last = lines(~cellfun(@isempty, lines));
        if isempty(last)
            last = {''};
        end
        missing = sprintf('a working interpreter (exit %d: %s)', status, last{end});
        return
    end
    items = lines(1:done - 1);
    items = items(~cellfun(@isempty, items));
    for k = 1:numel(items)                         % check_dependencies: 'what: how to fix'
        head = regexp(items{k}, '^([^:]+):', 'tokens', 'once');
        if ~isempty(head)
            items{k} = strtrim(head{1});
        end
    end
    missing = strjoin(items, ', ');
end

function p = first_file(cands)
    p = '';
    for k = 1:numel(cands)
        if ~isempty(cands{k}) && isfile(cands{k})
            p = cands{k};
            return
        end
    end
end

function v = get_field(s, path, default)
    v = default;
    for k = 1:numel(path)
        if ~isstruct(s) || ~isfield(s, path{k}) || isempty(s.(path{k}))
            return
        end
        s = s.(path{k});
    end
    v = s;
end
