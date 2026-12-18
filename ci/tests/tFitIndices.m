classdef tFitIndices < matlab.unittest.TestCase
    % Unit tests for osp_fitIndices (clamping of the Fit-tab selection
    % indices to the result that is displayed, Osprey_gLCM).

    properties
        Root
    end

    methods (TestClassSetup)
        function addOspreyToPath(tc)
            tc.Root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            if isempty(which('osp_fitIndices'))
                tc.applyFixture(matlab.unittest.fixtures.PathFixture(tc.Root, 'IncludingSubfolders', true));
            end
        end
    end

    methods
        function obj = mockObj(~, nStep, paraIndirect, nFidCols)
            opt = struct();
            if paraIndirect, opt.paraIndirect = 1; end
            obj = struct('Model', {cell(1, nStep)}, ...
                         'Options', {repmat({opt}, 1, nStep)}, ...
                         'Data', struct('fids', zeros(8, nFidCols)));
        end

        function [gui, M] = mockGui(tc, style, nSpec, nModel, nExp, nStep, paraIndirect, nFidCols)
            % metab: {basis, dataset, spectrum, experiment, modelPick}
            o = tc.mockObj(nStep, paraIndirect, nFidCols);
            metab = repmat({o}, [1 2 nSpec nExp nModel]);
            M.fit.results.metab = metab;
            M.fit.results.ref   = repmat({o}, [1 2]);
            M.fit.results.w     = repmat({o}, [1 2]);
            M.fit.results.mm    = repmat({o}, [1 2]);
            gui.fit.Names    = {'metab'; 'ref'; 'w'; 'mm'};
            gui.fit.Selected = find(strcmp(gui.fit.Names, style));
            gui.controls.Selected  = 1;
            gui.controls.act_x = 1;
            gui.controls.act_y = 1;
            gui.controls.act_z = 1;
            gui.controls.ModelPick = struct('Value', 1);
            gui.controls.ModelStep = struct('Value', nStep);
        end
    end

    methods (Test)
        function validIndicesAreKept(tc)
            [gui, M] = tc.mockGui('metab', 7, 3, 1, 3, false, 1);
            gui.controls.act_y = 6;
            gui.controls.ModelPick.Value = 2;
            gui.controls.ModelStep.Value = 2;
            [b, s, e, p, st] = osp_fitIndices(gui, M);
            tc.verifyEqual([b s e p st], [1 6 1 2 2]);
        end

        function singleSpectrumResultsClampStaleSpectrumIndex(tc)
            % Regression: spectrum index 4 left over from the metab tab
            % while ref/w/mm (one spectrum, one model) are displayed
            % -> "Index in position 3 exceeds array bounds"
            for style = {'ref', 'w', 'mm'}
                [gui, M] = tc.mockGui(style{1}, 7, 3, 1, 3, false, 1);
                gui.controls.act_y = 4;
                gui.controls.act_z = 2;
                gui.controls.act_x = 3;
                gui.controls.ModelPick.Value = 2;
                [b, s, e, p] = osp_fitIndices(gui, M);
                tc.verifyEqual([b s e p], [1 1 1 1], style{1});
            end
        end

        function modelStepIsClampedToNumberOfSteps(tc)
            [gui, M] = tc.mockGui('metab', 1, 1, 1, 3, false, 1);
            gui.controls.ModelStep.Value = 5;
            [~, ~, ~, ~, st] = osp_fitIndices(gui, M);
            tc.verifyEqual(st, 3);
        end

        function experimentRangeDependsOnJointFit(tc)
            % Joint (paraIndirect) fit: one stored result, displayed
            % experiments = columns of the fitted data
            [gui, M] = tc.mockGui('metab', 1, 1, 1, 2, true, 4);
            gui.controls.act_x = 3;
            [~, ~, e, ~, ~, nExp] = osp_fitIndices(gui, M);
            tc.verifyEqual([e nExp], [3 4]);
            gui.controls.act_x = 9;
            [~, ~, e] = osp_fitIndices(gui, M);
            tc.verifyEqual(e, 4);

            % Independent fits: one stored result per experiment
            [gui, M] = tc.mockGui('metab', 1, 1, 5, 2, false, 1);
            gui.controls.act_x = 9;
            [~, ~, e, ~, ~, nExp] = osp_fitIndices(gui, M);
            tc.verifyEqual([e nExp], [5 5]);
        end

        function invalidDatasetAndZeroIndicesAreClamped(tc)
            [gui, M] = tc.mockGui('metab', 2, 2, 1, 1, false, 1);
            gui.controls.Selected = 9;
            gui.controls.act_y = 0;
            gui.controls.ModelPick.Value = 7;
            [~, s, ~, p] = osp_fitIndices(gui, M);
            tc.verifyEqual([s p], [1 2]);
        end
    end
end
