classdef (SharedTestFixtures = {prestus_paths}, TestTags = {'unit'}) test_babelbrain_material_on_grid < matlab.unittest.TestCase
% TEST_BABELBRAIN_MATERIAL_ON_GRID  BabelBrain's material map and medium on the PRESTUS grid.
%
% The tissue-label map is attached only on the label path (with
% babelbrain.medium 'prestus' or a ct_mapping the indices are property
% classes or HU levels); the medium (density, sound speed, attenuation) is
% read from /Material for every mode, NaN outside BabelBrain's domain. The
% .h5 files are written in numpy row order (N x 5), as BabelBrain writes them.
%
%   Run with:   results = runtests('tests/test_babelbrain_material_on_grid.m');
%
% See also: BABELBRAIN_MATERIAL_ON_GRID, READ_BABELBRAIN_OUTPUT, BABELBRAIN_PROPERTY_MAPS

    properties
        TmpDir
    end

    properties (TestParameter)
        mode = struct('prestus', struct('medium', 'prestus', 'ct_mapping', ''), ...
                      'ct',      struct('medium', 'labels',  'ct_mapping', 'Webb-Marsac'))
        nmat = struct('five', 5, 'many', 950)   % 5 x 5 is the transpose-ambiguous case
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.TmpDir = tempname;
            mkdir(tc.TmpDir);
            tc.addTeardown(@() rmdir(tc.TmpDir, 's'));
        end
    end

    methods (Test)
        function labelPathKeepsLabelMap(tc)
            m1 = cat(3, [0 1; 2 3], [4 5; 1 0]);
            sd = babelbrain_material_on_grid(struct(), m1, tc.h5(5), {'Material', 'MaterialMap'}, ...
                tc.params('labels', ''));
            tc.verifyEqual(sd.babelbrain_material_map, max(m1 - 1, 0));
        end

        function nonLabelModesDropLabelMap(tc, mode)
            m1 = cat(3, [0 1; 2 3], [4 5; 1 0]);
            sd = babelbrain_material_on_grid(struct(), m1, tc.h5(5), {'Material', 'MaterialMap'}, ...
                tc.params(mode.medium, mode.ct_mapping));
            tc.verifyFalse(isfield(sd, 'babelbrain_material_map'), ...
                'material indices are not tissue labels in this mode');
            tc.verifyTrue(isfield(sd, 'babelbrain_medium'), 'the medium is read in every mode');
        end

        function mediumFromMaterialTable(tc, nmat)
            [f, Mpy] = tc.h5(nmat);
            m1 = zeros(3, 3, 2);
            m1(1, 1, 1) = 1; m1(2, 2, 1) = nmat; m1(3, 1, 2) = 3;   % materials 0, nmat-1, 2
            sd = babelbrain_material_on_grid(struct(), m1, f, {'Material'}, tc.params('labels', ''));
            bbm = sd.babelbrain_medium;
            tc.verifyEqual(bbm.in_domain, m1 > 0);
            for k = find(m1(:) > 0)'
                tc.verifyEqual(double(bbm.density(k)),     Mpy(m1(k), 1), 'RelTol', 1e-6);
                tc.verifyEqual(double(bbm.sound_speed(k)), Mpy(m1(k), 2), 'RelTol', 1e-6);
                tc.verifyEqual(double(bbm.alpha_np(k)),    Mpy(m1(k), 4), 'RelTol', 1e-6);
            end
            tc.verifyTrue(all(isnan(bbm.density(m1 == 0))), 'NaN outside BabelBrain''s domain');
        end

        function indexBeyondTableIsClamped(tc)
            m1 = [1 7];   % index 6 with a 5-row table
            sd = tc.verifyWarning(@() babelbrain_material_on_grid(struct(), m1, tc.h5(5), {'Material'}, ...
                tc.params('labels', '')), 'read_babelbrain_output:materialIndexRange');
            tc.verifyTrue(all(isfinite(sd.babelbrain_medium.density)));
        end

        function noMaterialDatasetLeavesMedium(tc)
            sd = babelbrain_material_on_grid(struct(), [1 2], '', {'MaterialMap'}, tc.params('labels', ''));
            tc.verifyFalse(isfield(sd, 'babelbrain_medium'));
            tc.verifyEqual(sd.babelbrain_material_map, [0 1]);
        end
    end

    methods
        function p = params(~, medium, ct)
            p = struct('babelbrain', struct('medium', medium, 'ct_mapping', ct));
        end

        function [f, Mpy] = h5(tc, n)
            % /Material as BabelBrain writes it: numpy (n x 5) rows of
            % [density, LongSoS, ShearSoS, LongAtt, ShearAtt]; MATLAB stores it transposed.
            k = (1:n)';
            Mpy = [1000 + k, 1500 + 2 * k, zeros(n, 1), 0.1 * k, zeros(n, 1)];
            f = fullfile(tc.TmpDir, sprintf('mat%d.h5', n));
            if ~isfile(f)
                h5create(f, '/Material', [5 n]);
                h5write(f, '/Material', Mpy.');
            end
        end
    end
end
