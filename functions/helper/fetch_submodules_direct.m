function ok = fetch_submodules_direct(root, paths, options)
% FETCH_SUBMODULES_DIRECT  Check out submodules at their pinned commits without 'git submodule'
%
% Fallback for PRESTUS_SETUP when 'git submodule update' fails. On Windows,
% 'git submodule' is a shell script that cannot always find its helper
% (git-sh-setup) when git is started from MATLAB. This function uses only
% git's built-in commands (config, ls-tree, init, fetch, checkout): for
% each submodule path it reads the URL from .gitmodules and the pinned
% commit from the superproject's HEAD, fetches that commit into the empty
% folder, and checks it out. It also records the URL in the superproject's
% .git/config, as 'git submodule init' would, so that a later
% 'git submodule update' recognises the folder.
%
% Use as:
%   ok = fetch_submodules_direct(root, {'external/k-wave'})
%   ok = fetch_submodules_direct(root, paths, Git=git_exe, Env=env)
%
% Input:
%   root  - (1,:) char, the superproject (a git clone)
%   paths - (1,:) cell of char, submodule paths relative to root, '/'-separated
%
% Name-value options:
%   Git - (1,:) char, git program (default 'git')
%   Env - (1,1) struct, environment for RUN_COMMAND (default none)
%
% Output:
%   ok - (1,n) logical, true where the folder now holds the pinned commit
%
% See also: PRESTUS_SETUP, RUN_COMMAND

arguments
    root (1,:) char
    paths (1,:) cell
    options.Git (1,:) char = 'git'
    options.Env (1,1) struct = struct()
end

    ok = false(1, numel(paths));
    git = @(varargin) run_command([{options.Git}, varargin], 'Env', options.Env);

    % map path -> submodule name (the name is the key in .gitmodules)
    [status, out] = git('-C', root, 'config', '-f', '.gitmodules', ...
        '--get-regexp', '^submodule\..*\.path$');
    if status ~= 0
        warning('prestus:submodules', 'Cannot read %s:\n%s', ...
            fullfile(root, '.gitmodules'), strtrim(out));
        return
    end
    names = containers.Map();
    for line = strsplit(strtrim(out), newline)
        tok = regexp(strtrim(line{1}), '^submodule\.(.+)\.path\s+(.+)$', 'tokens', 'once');
        if ~isempty(tok)
            names(strtrim(tok{2})) = tok{1};
        end
    end

    for i = 1:numel(paths)
        p = strrep(paths{i}, '\', '/');
        if ~isKey(names, p)
            warning('prestus:submodules', '%s is not a submodule in .gitmodules.', p);
            continue
        end
        name = names(p);
        [s1, url] = git('-C', root, 'config', '-f', '.gitmodules', '--get', ...
            ['submodule.' name '.url']);
        [s2, tree] = git('-C', root, 'ls-tree', 'HEAD', '--', p);
        sha = regexp(tree, '^160000 commit ([0-9a-f]{40})', 'tokens', 'once', 'lineanchors');
        if s1 ~= 0 || s2 ~= 0 || isempty(sha)
            warning('prestus:submodules', ['Cannot find the URL or pinned commit of %s ' ...
                '(git config: %s; git ls-tree: %s).'], p, strtrim(url), strtrim(tree));
            continue
        end
        url = strtrim(url);
        sha = sha{1};
        dest = fullfile(root, p);
        if ~isfolder(dest)
            mkdir(dest);
        end
        steps = {{'-C', dest, 'init', '-q'}, ...
                 {'-C', dest, 'remote', 'add', 'origin', url}};
        failed = run_steps(git, steps);
        if isempty(failed)
            % a commit by its id: shallow where the server allows it (GitHub
            % does), otherwise everything and then the commit
            if git('-C', dest, 'fetch', '-q', '--depth', '1', 'origin', sha) == 0
                failed = run_steps(git, {{'-C', dest, 'checkout', '-q', 'FETCH_HEAD'}});
            else
                failed = run_steps(git, {{'-C', dest, 'fetch', '-q', '--tags', 'origin'}, ...
                                         {'-C', dest, 'checkout', '-q', sha}});
            end
        end
        if ~isempty(failed)
            warning('prestus:submodules', 'Fetching %s from %s failed:\n%s', p, url, failed);
            continue
        end
        git('-C', root, 'config', ['submodule.' name '.url'], url);
        git('-C', root, 'config', ['submodule.' name '.active'], 'true');
        [s3, head] = git('-C', dest, 'rev-parse', 'HEAD');
        ok(i) = s3 == 0 && strcmp(strtrim(head), sha);
        if ok(i)
            fprintf('Fetched %s at %s\n', p, sha(1:7));
        end
    end
end

function failed = run_steps(git, steps)
% '' when every step succeeded, otherwise the failing step's output
    failed = '';
    for k = 1:numel(steps)
        [status, out] = git(steps{k}{:});
        if status ~= 0
            failed = sprintf('git %s (exit %d): %s', strjoin(steps{k}, ' '), ...
                status, strtrim(out));
            return
        end
    end
end
