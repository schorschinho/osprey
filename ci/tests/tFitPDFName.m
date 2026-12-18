classdef tFitPDFName < matlab.unittest.TestCase
    % Unit tests for osp_fitPDFName (Osprey_gLCM fit PDF file names).

    properties
        Root
    end

    methods (TestClassSetup)
        function addOspreyToPath(tc)
            tc.Root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            if isempty(which('osp_fitPDFName'))
                tc.applyFixture(matlab.unittest.fixtures.PathFixture(tc.Root, 'IncludingSubfolders', true));
            end
        end
    end

    methods
        function M = mockCont(~, specNames, nExp, nModel)
            % Fake MRSCont with FitObject-like structs: results.metab is
            % {basis, dataset, spectrum, experiment, modelPick}.
            nSpec = numel(specNames);
            metab = cell(1, 2, nSpec, nExp, nModel);
            for k = 1:2
                for s = 1:nSpec
                    for e = 1:nExp
                        for m = 1:nModel
                            metab{1,k,s,e,m} = struct('Data', struct('spec_name', specNames{s}, 'fids', 1), ...
                                                      'Options', {{struct()}});
                        end
                    end
                end
            end
            M.fit.results.metab = metab;
            M.fit.results.w     = {struct('Data', struct('spec_name', 'w'), 'Options', {{struct()}}), ...
                                   struct('Data', struct('spec_name', 'w'), 'Options', {{struct()}})};
            M.files = {fullfile('d','sub-01','a.sdat'), fullfile('d','sub-02','a.sdat')};
        end
    end

    methods (Test)
        function spectrumNameFollowsIndex(tc)
            names = {'A','B','C','D','diff1','diff2','sum'};
            M = tc.mockCont(names, 1, 1);
            out = cell(1, numel(names));
            for s = 1:numel(names)
                out{s} = osp_fitPDFName(M, 'metab', 1, 1, s, 1, 1);
                tc.verifyEqual(out{s}, ['a_OspreyFit_' names{s} '.pdf']);
            end
            tc.verifyEqual(numel(unique(out)), numel(names));
        end

        function modelAndExperimentAddedWhenMultiple(tc)
            M = tc.mockCont({'diff1'}, 2, 2);
            tc.verifyEqual(osp_fitPDFName(M, 'metab', 1, 2, 1, 2, 2), 'a_OspreyFit_diff1_model2_exp2.pdf');
            tc.verifyEqual(osp_fitPDFName(M, 'metab', 1, 2, 1, 1, 1, 3), 'a_OspreyFit_diff1_model1_exp1_step3.pdf');
        end

        function waterUsesStyleAndDatasetIndex(tc)
            M = tc.mockCont({'A','diff1'}, 1, 1);
            tc.verifyEqual(osp_fitPDFName(M, 'w', 1, 2, 1, 1, 1), 'a_OspreyFit_w.pdf');
        end

        function multiScanFileListUsesFirstScan(tc)
            M = tc.mockCont({'A'}, 1, 1);
            M.files = {fullfile('d','x1.sdat'), fullfile('d','y1.sdat'); fullfile('d','x2.sdat'), fullfile('d','y2.sdat')};
            tc.verifyEqual(osp_fitPDFName(M, 'metab', 1, 2, 1, 1, 1), 'y1_OspreyFit_A.pdf');
        end
    end
end
