classdef tNavMemory < matlab.unittest.TestCase
    % Unit tests for osp_navMemory (per-tab navigation index memory).

    methods (TestClassSetup)
        function addOspreyToPath(tc)
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            if isempty(which('osp_navMemory'))
                tc.applyFixture(matlab.unittest.fixtures.PathFixture(root, 'IncludingSubfolders', true));
            end
        end
    end

    methods (Test)
        function recallWithoutSaveGivesOnes(tc)
            g = MockGui();
            tc.verifyEqual(osp_navMemory(g, 'recall', 'fit_metab', [1 7 1]), [1 1 1]);
        end

        function savedPositionIsRestored(tc)
            g = MockGui();
            g.controls.act_y = 2;
            osp_navMemory(g, 'save', 'fit_metab');
            g.controls.act_y = 1;      % e.g. after visiting 'ref'
            tc.verifyEqual(osp_navMemory(g, 'recall', 'fit_metab', [1 7 1]), [1 2 1]);
        end

        function keysAreIndependent(tc)
            g = MockGui();
            g.controls.act_y = 5;  osp_navMemory(g, 'save', 'fit_metab');
            g.controls.act_y = 1;  osp_navMemory(g, 'save', 'fit_ref');
            tc.verifyEqual(osp_navMemory(g, 'recall', 'fit_metab', [1 7 1]), [1 5 1]);
            tc.verifyEqual(osp_navMemory(g, 'recall', 'fit_ref',   [1 1 1]), [1 1 1]);
        end

        function restoredPositionIsClampedToTarget(tc)
            % Spectrum 5 remembered, but the target only has one spectrum
            g = MockGui();
            g.controls.act_y = 5;
            osp_navMemory(g, 'save', 'tab2');
            tc.verifyEqual(osp_navMemory(g, 'recall', 'tab2', [1 1 1]), [1 1 1]);
            tc.verifyEqual(osp_navMemory(g, 'recall', 'tab2', [1 3 1]), [1 3 1]);
        end
    end
end
