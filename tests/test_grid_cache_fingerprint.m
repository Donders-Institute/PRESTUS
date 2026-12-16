classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_grid_cache_fingerprint < matlab.unittest.TestCase
% TEST_GRID_CACHE_FINGERPRINT  Content fingerprint of grid caches (kept acoustic fields).
%
% Two cache files with the same labels and pseudo-CT have the same
% fingerprint whatever their name, date, or other variables; any change of
% one label, of the pseudo-CT, of the array size, or of the label class gives
% another (negative controls). A missing file or one without medium_masks
% gives ''. A rewritten file is hashed again (the in-session memo follows the
% file version). GRID_CACHE_FILENAME follows io.preproc_affix, else
% io.output_affix. Temporary files only, no k-Wave.
%
%   results = runtests('tests/test_grid_cache_fingerprint.m');

    properties
        dir
    end

    methods (TestMethodSetup)
        function make_dir(tc)
            tc.dir = tempname;
            mkdir(tc.dir);
            tc.addTeardown(@() rmdir(tc.dir, 's'));
        end
    end

    methods (Test)

        function test_same_content_same_fingerprint(tc)
            [m, ct] = tc.head();
            a = tc.write('a.mat', m, ct, 'trans_pos', [1 2 3]);
            b = tc.write('b.mat', m, ct, 'trans_pos', [9 9 9]);   % other name and variables
            fa = grid_cache_fingerprint(a);
            tc.verifyEqual(strlength(string(fa)), 32);
            tc.verifyEqual(grid_cache_fingerprint(b), fa);
        end

        function test_changed_content_changes_fingerprint(tc)
            [m, ct] = tc.head();
            f0 = grid_cache_fingerprint(tc.write('ref.mat', m, ct));
            m1 = m; m1(5, 6, 7) = m1(5, 6, 7) + 1;              % one voxel relabelled
            ct1 = ct; ct1(3, 3, 3) = ct1(3, 3, 3) + 1;          % one pseudo-CT value
            variants = {
                'label', m1, ct
                'pseudoCT', m, ct1
                'no pseudoCT', m, []
                'size', m(1:end-1, :, :), ct(1:end-1, :, :)
                'class', int16(m), ct};
            for k = 1:size(variants, 1)
                f = grid_cache_fingerprint(tc.write(sprintf('v%d.mat', k), variants{k, 2}, variants{k, 3}));
                tc.verifyNotEqual(f, f0, variants{k, 1});
            end
        end

        function test_missing_inputs_give_empty(tc)
            tc.verifyEqual(grid_cache_fingerprint(fullfile(tc.dir, 'none.mat')), '');
            other = fullfile(tc.dir, 'other.mat');
            x = 1; save(other, 'x');
            tc.verifyEqual(grid_cache_fingerprint(other), '');
        end

        function test_rewritten_file_is_hashed_again(tc)
            [m, ct] = tc.head();
            f = tc.write('re.mat', m, ct);
            f0 = grid_cache_fingerprint(f);
            pause(1.1);                                          % new modification time
            m(1) = m(1) + 1;
            tc.write('re.mat', m, ct);
            tc.verifyNotEqual(grid_cache_fingerprint(f), f0);
        end

        function test_filename_follows_affixes(tc)
            p = struct('subject_id', 7, 'simulation', struct('medium', 'layered'), ...
                       'io', struct('dir_cache', tc.dir, 'output_affix', '_desc-x'));
            tc.verifyEqual(grid_cache_filename(p), fullfile(tc.dir, 'sub-007_layered_grid_cache_desc-x.mat'));
            p.io.preproc_affix = '_desc-x_desc-asyncPreproc';
            tc.verifyEqual(grid_cache_filename(p), ...
                fullfile(tc.dir, 'sub-007_layered_grid_cache_desc-x_desc-asyncPreproc.mat'));
        end

    end

    methods (Access = private)
        function [m, ct] = head(~)
            m = uint8(randi([0 6], 12, 10, 8));
            ct = single(1000 * rand(12, 10, 8));
        end

        function f = write(tc, name, medium_masks, pseudoCT, varargin)
            f = fullfile(tc.dir, name);
            S = struct('medium_masks', medium_masks, 'pseudoCT', pseudoCT);
            for k = 1:2:numel(varargin)
                S.(varargin{k}) = varargin{k + 1};
            end
            save(f, '-struct', 'S', '-v7.3');
        end
    end

end
