function [hash, version_str, info] = prestus_version(prestus_path)
% PRESTUS_VERSION  Print PRESTUS version info and optionally return the git hash.
%
% Resolves the PRESTUS root (via get_prestus_path if not supplied), then uses
% git to retrieve the short commit hash, branch name, and commit date.
%
% Use as:
%   prestus_version()                    % print only
%   hash = prestus_version()             % print and return short commit hash
%   [hash, ver] = prestus_version()      % also return the version label
%   [hash, ver, info] = prestus_version()   % also return a provenance struct
%   hash = prestus_version(prestus_path)
%
% Input:
%   prestus_path - path to the PRESTUS root directory (optional)
%
% Output:
%   hash        - short git commit hash string, or 'unknown' if git is unavailable
%   version_str - the version this code is, or leads to (or 'unknown'):
%                   on a tagged commit       the tag            v0.7.0, v0.7.0-rc1
%                   between tags             VERSION-<n>-g<hash> v0.8.0-dev-15-g1a2b3c4d
%                                            (n commits after the newest tag)
%                   no tag reachable         VERSION-g<hash>
%                   no git                   VERSION
%                 The VERSION file names the version the code leads to: on
%                 development vX.Y.0-dev (or the last release candidate), so a
%                 development build after release v0.7.0 reads
%                 v0.8.0-dev-<n>-g<hash>, not v0.7.0-<n>-g<hash>; on main after a
%                 release it names that release (patch builds v0.7.0-<n>-g<hash>).
%                 Without a VERSION file the label is git describe's.
%   info        - struct with fields version (= version_str), commit,
%                 commit_date (yyyy-mm-dd), branch, dirty ('yes' when tracked
%                 files differ from the commit, 'no', or 'unknown'), and
%                 describe (git describe --tags --long --always, '' without
%                 git). The dirty check runs only when info is requested, and
%                 for at most 5 s: on a network drive git status reads every
%                 tracked file and can take minutes, so dirty is then
%                 'unknown' (with a note).
%
% See also: KWAVE_VERSION, SIMNIBS_VERSION, PATH_LOG_SETUP

    if nargin == 0
        prestus_path = get_prestus_path;
    end

    hash        = 'unknown';
    version_str = 'unknown';
    branch      = '';
    date        = '';
    dirty       = 'unknown';
    describe_str = '';

    try
        % run_command invokes git directly via argv, no shell at all --
        % prestus_path reaches the process as a literal argument
        % regardless of its contents.
        [status, git_info] = run_command({'git', '-C', prestus_path, 'rev-parse', '--short', 'HEAD'});
        [b_status, b_out]  = run_command({'git', '-C', prestus_path, 'branch', '--show-current'});
        [d_status, d_out]  = run_command({'git', '-C', prestus_path, '--no-pager', 'log', '-1', '--format=%cd', '--date=short'});
        if b_status == 0, branch = strtrim(b_out); end   % else git's error text, not a branch
        if d_status == 0, date   = strtrim(d_out); end

        if status == 0 && ~isempty(strtrim(git_info))
            hash = strtrim(git_info);
        end

        [tag_status, tag_str] = run_command({'git', '-C', prestus_path, 'describe', '--tags', '--long', '--always'});
        if tag_status == 0
            describe_str = strtrim(tag_str);
        end
        version_str = version_label(describe_str, read_version_file(prestus_path));

        if nargout >= 3 && ~strcmp(hash, 'unknown')
            % Tracked files only: untracked files (local scratch) do not
            % change what the toolbox computes.
            % --no-optional-locks: git status takes no index.lock, so
            % stopping it at the time limit cannot leave a stale lock behind
            dirty_timeout_s = 5;
            [st_status, st_out] = run_command({'git', '-C', prestus_path, '--no-optional-locks', 'status', ...
                '--porcelain', '--untracked-files=no'}, 'Timeout', dirty_timeout_s);
            if st_status == 0
                if isempty(strtrim(st_out)), dirty = 'no'; else, dirty = 'yes'; end
            elseif st_status == 124
                fprintf(['PRESTUS: git status took longer than %d s (PRESTUS on a network ' ...
                    'drive?); whether the code has local changes is recorded as unknown.\n'], ...
                    dirty_timeout_s);
            end
        end

        if nargout == 0
            fprintf('============================================================ \n');
            fprintf('PRESTUS %s \n', version_str);
            fprintf('Commit: %s (branch: %s)  \n', hash, branch);
            fprintf('Commit date: %s \n', date);
            fprintf('============================================================ \n');
        end
    catch
        if nargout == 0
            fprintf('Could not retrieve git repo status\n');
        end
    end

    if strcmp(version_str, 'unknown')   % git failed before the label was set
        version_str = version_label('', read_version_file(prestus_path));
    end

    info = struct('version', version_str, 'commit', hash, 'commit_date', date, ...
        'branch', branch, 'dirty', dirty, 'describe', describe_str);

end

function label = version_label(describe_str, version_file)
% The version being built, not the last one released (see the help above).
%   describe_str  git describe --tags --long --always: '<tag>-<n>-g<hash>', or a
%                 bare hash when no tag is reachable; '' without git
%   version_file  the VERSION file's first line; '' when there is none
    long = regexp(describe_str, '^(.+)-(\d+)-g([0-9a-f]+)$', 'tokens', 'once');
    is_hash = ~isempty(regexp(describe_str, '^[0-9a-f]{4,40}$', 'once'));
    if ~isempty(long) && strcmp(long{2}, '0')
        label = long{1};                                         % on a tag
    elseif ~isempty(long) && ~isempty(version_file)
        label = sprintf('%s-%s-g%s', version_file, long{2}, long{3});
    elseif is_hash && ~isempty(version_file)
        label = sprintf('%s-g%s', version_file, describe_str);   % no tag reachable
    elseif ~isempty(describe_str)
        label = describe_str;                                    % no VERSION file
    elseif ~isempty(version_file)
        label = version_file;                                    % no git
    else
        label = 'unknown';
    end
end

function v = read_version_file(prestus_path)
    v = '';
    f = fullfile(prestus_path, 'VERSION');
    if isfile(f)
        v = strtrim(fileread(f));
        v = strtrim(regexprep(v, '[\r\n].*', ''));
    end
end
