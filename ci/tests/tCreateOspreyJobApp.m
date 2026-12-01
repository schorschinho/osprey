classdef tCreateOspreyJobApp < matlab.uitest.TestCase
    % Tests for the CreateOspreyJob app (programmatic API and gestures).

    properties
        App
        Tmp
        Root
    end

    methods (TestClassSetup)
        function addOspreyToPath(tc)
            % Put Osprey on the path for the duration of the tests (if needed).
            tc.Root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            if isempty(which('OspreyJob'))
                tc.applyFixture(matlab.unittest.fixtures.PathFixture(tc.Root, 'IncludingSubfolders', true));
            end
        end
    end

    methods (TestMethodSetup)
        function launch(tc)
            % Open a fresh app (closed again after each test) and a temporary folder.
            f = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.Tmp = f.Folder;
            tc.App = CreateOspreyJob;
            tc.addTeardown(@() delete(tc.App));
        end
    end

    methods
        function b = plusButton(tc)
            % The large "+ Add dataset" card at the end of the dataset list
            all = findall(tc.App.Fig, 'Type', 'uibutton');
            isPlus = arrayfun(@(x) endsWith(char(x.Text), 'Add dataset') && x.FontSize == 16, all);
            b = all(find(isPlus, 1));
        end
    end

    methods (Test)
        function plusButtonAddsDatasets(tc)
            % Pressing the "+ Add dataset" card adds datasets; removing works.
            tc.App.showSection('Datasets');
            tc.press(tc.plusButton());      % toolbar or "+" card
            tc.press(tc.plusButton());
            tc.verifyNumElements(tc.App.Job.datasets, 2);
            tc.App.removeDataset(1);
            tc.verifyNumElements(tc.App.Job.datasets, 1);
        end

        function buildSaveAndLoadJob(tc)
            % Build a two-dataset job in the app, save as JSON and .m, and load both
            % with OspreyJob.
            nii = fullfile(tc.Root, 'exampledata', 'nifti-mrs');
            tc.App.showSection('Datasets');
            for s = {'01', '02'}
                tc.App.addDataset();
                k = numel(tc.App.Job.datasets);
                mrs = fullfile(nii, ['sub-' s{1}], 'ses-01', 'mrs');
                tc.App.setDatasetFile(k, 'metab', fullfile(mrs, ['sub-' s{1} '_ses-01_SVS.nii.gz']));
                tc.App.setDatasetFile(k, 'ref', fullfile(mrs, ['sub-' s{1} '_ses-01_SVS-ref.nii.gz']));
            end
            tc.verifyEqual({tc.App.Job.datasets.label}, {'sub-01_ses-01', 'sub-02_ses-01'});
            tc.App.setField('outputFolder', fullfile(tc.Tmp, 'out'));
            tc.App.setField('savePDF', 1);
            tc.App.showSection('Study');
            seg = findobj(tc.App.Fig, 'Type', 'uistatebutton', 'Text', 'MEGA');
            tc.press(seg);
            tc.verifyEqual(tc.App.Job.seqType, 'MEGA');
            tc.verifyEqual(tc.App.Job.editTarget, {'GABA'});
            tc.verifyNumElements(tc.App.Job.ModelProcedure.metab, 2);
            tc.App.setField('seqType', 'unedited');
            tc.App.showSection('Review');
            errs = tc.App.Issues(strcmp({tc.App.Issues.severity}, 'error'));
            tc.verifyEmpty(errs);
            file = tc.App.saveJSON(fullfile(tc.Tmp, 'appJob.json'));
            M = OspreyJob(file, 0, '11');
            diary off
            tc.verifyEqual(M.nDatasets, 2);
            tc.verifyEqual(M.opts.savePDF, 1);
            mfile = tc.App.exportM(fullfile(tc.Tmp, 'appJob.m'));
            M2 = OspreyJob(mfile, 0, '11');
            diary off
            tc.verifyEqual(M2.files, M.files);
        end

        function importBidsAndReopen(tc)
            % BIDS import sets datasets/sequence; a saved job re-opens unchanged.
            n = tc.App.importBIDS(fullfile(tc.Root, 'ci', 'rawdata_CI'), false);
            tc.verifyEqual(n, 2);
            tc.verifyEqual(tc.App.Job.seqType, 'HERMES');   % first acquisition found
            tc.App.setField('outputFolder', fullfile(tc.Tmp, 'bidsOut'));
            file = tc.App.saveJSON(fullfile(tc.Tmp, 'bids.json'));
            app2 = CreateOspreyJob(file);
            tc.addTeardown(@() delete(app2));
            tc.verifyEqual(numel(app2.Job.datasets), 2);
            tc.verifyEqual(app2.Job.seqType, 'HERMES');
            tc.verifyEqual(osp_writeJobJSON(app2.Job), osp_writeJobJSON(tc.App.Job));
        end

        function methodSwitchShowsCards(tc)
            % Switching to LCModel and visiting all sections works and validates.
            tc.App.showSection('Fitting');
            tc.App.setField('method', 'LCModel');
            iss = osp_jobValidate(tc.App.Job);
            tc.verifyTrue(any(contains({iss.message}, 'LCModel requires a basis set')));
            tc.App.setField('includeMetabs', {'NAA', 'Cr'});
            tc.App.showSection('Output');
            tc.App.showSection('Processing');
            tc.App.showSection('Quantification');
            tc.App.showSection('Review');
            tc.verifyEqual(tc.App.Job.includeMetabs, {'NAA', 'Cr'});
        end
    end
end
