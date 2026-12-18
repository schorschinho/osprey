classdef tSubTabSync < matlab.unittest.TestCase
    % Unit tests for osp_syncSubTabs (name-based sub-tab synchronisation)
    % and osp_quantLimits (Quantify-tab navigation limits).

    methods (TestClassSetup)
        function addOspreyToPath(tc)
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            if isempty(which('osp_syncSubTabs'))
                tc.applyFixture(matlab.unittest.fixtures.PathFixture(root, 'IncludingSubfolders', true));
            end
        end
    end

    methods
        function g = mockGui(~, rawTitles, proTitles, fitTitles)
            g = MockGui();
            g.layout.rawTab = struct('TabTitles', {rawTitles});
            g.layout.proTab = struct('TabTitles', {proTitles});
            g.layout.fitTab = struct('TabTitles', {fitTitles});
            g.load.Selected = 1; g.process.Selected = 1; g.fit.Selected = 1;
        end
    end

    methods (Test)
        function leavingLoadOnWater(tc)
            g = tc.mockGui({'metabolites','MM','reference','MM reference','water'}, ...
                           {'metab','mm','ref','mm_ref','w'}, {'metab','ref','w','mm'});
            g.load.Selected = 5;
            osp_syncSubTabs(g, 1);
            tc.verifyEqual([g.load.Selected g.process.Selected g.fit.Selected], [5 5 3]);
        end

        function leavingFitOnMM(tc)
            % Fit order differs from Load/Process: 'mm' is 4th there but 2nd elsewhere
            g = tc.mockGui({'metabolites','MM','reference','water'}, ...
                           {'metab','mm','ref','w'}, {'metab','ref','w','mm'});
            g.fit.Selected = 4;
            osp_syncSubTabs(g, 3);
            tc.verifyEqual([g.load.Selected g.process.Selected g.fit.Selected], [2 2 4]);
        end

        function leavingProcessOnRef(tc)
            g = tc.mockGui({'metabolites','reference','water'}, {'metab','ref','w'}, {'metab','ref','w'});
            g.process.Selected = 2;
            osp_syncSubTabs(g, 2);
            tc.verifyEqual([g.load.Selected g.process.Selected g.fit.Selected], [2 2 2]);
        end

        function targetWithoutMatchingTabIsLeftAlone(tc)
            % mm_ref exists on Load and Process but there is no fit tab for it
            g = tc.mockGui({'metabolites','MM','MM reference'}, {'metab','mm','mm_ref'}, {'metab','mm'});
            g.fit.Selected = 2;
            g.load.Selected = 3;
            osp_syncSubTabs(g, 1);
            tc.verifyEqual([g.process.Selected g.fit.Selected], [3 2]);
        end

        function misspelledTitleIsRecognised(tc)
            % osp_iniLoadWindow can create the title ' MMreference'
            g = tc.mockGui({'metabolites','MM',' MMreference','water'}, ...
                           {'metab','mm','mm_ref','w'}, {'metab','w'});
            g.load.Selected = 3;
            osp_syncSubTabs(g, 1);
            tc.verifyEqual(g.process.Selected, 3);
        end

        function otherTabsDoNothing(tc)
            g = tc.mockGui({'metabolites','reference'}, {'metab','ref'}, {'metab','ref'});
            g.load.Selected = 2;
            osp_syncSubTabs(g, 5);
            tc.verifyEqual([g.load.Selected g.process.Selected g.fit.Selected], [2 1 1]);
        end

        function quantLimitsFollowNamesArray(tc)
            M.quantify.names.metab = cell(2, 3, 4, 1);
            tc.verifyEqual(osp_quantLimits(M, 'metab', [9 9 9]), [4 3 2]);
            tc.verifyEqual(osp_quantLimits(M, 'other', [9 9 9]), [9 9 9]);
        end
    end
end
