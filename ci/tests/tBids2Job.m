classdef tBids2Job < matlab.unittest.TestCase
    % Unit tests for the BIDS scanner (osp_bids2job) and the BIDS-App
    % entry point (OspreyBIDSApp).

    properties
        Root    % Osprey root folder
        Tmp     % temporary folder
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
        function setup(tc)
            % Fresh temporary folder per test.
            f = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.Tmp = f.Folder;
        end
    end

    methods
        function touch(~, file, content)
            % Create FILE (and its folder), optionally with text CONTENT.
            folder = fileparts(file);
            if ~isfolder(folder), mkdir(folder); end
            fid = fopen(file, 'w');
            if nargin > 2, fwrite(fid, content); end
            fclose(fid);
        end
    end

    methods (Test)
        function bidsMrsLayout(tc)
            % BIDS-MRS naming with sessions, sidecar echo times, MM data
            b = fullfile(tc.Tmp, 'bids');
            for s = {'01', '02'}
                mrs = fullfile(b, ['sub-' s{1}], 'ses-pre', 'mrs');
                pre = ['sub-' s{1} '_ses-pre_'];
                tc.touch(fullfile(mrs, [pre 'acq-press_svs.nii.gz']));
                tc.touch(fullfile(mrs, [pre 'acq-press_svs.json']), '{"EchoTime": 0.030}');
                tc.touch(fullfile(mrs, [pre 'acq-press_mrsref.nii.gz']));
                tc.touch(fullfile(mrs, [pre 'acq-press_mrsref.json']), '{"EchoTime": 0.030}');
                tc.touch(fullfile(mrs, [pre 'acq-shortTE_mrsref.nii.gz']));
                tc.touch(fullfile(mrs, [pre 'acq-shortTE_mrsref.json']), '{"EchoTime": 0.010}');
                tc.touch(fullfile(mrs, [pre 'acq-press_inv-mm_svs.nii.gz']));
                tc.touch(fullfile(mrs, [pre 'acq-press_unloc.nii.gz']));
                tc.touch(fullfile(b, ['sub-' s{1}], 'ses-pre', 'anat', [pre 'T1w.nii.gz']));
            end
            tc.touch(fullfile(b, 'participants.tsv'), sprintf('participant_id\tage\tgroup\nsub-01\t30\tcontrol\nsub-02\t40\tpatient\n'));
            [ds, rep] = osp_bids2job(b, 'statFile', fullfile(tc.Tmp, 'stat.csv'));
            tc.verifyNumElements(ds, 2);
            tc.verifyTrue(endsWith(ds(1).metab, 'sub-01_ses-pre_acq-press_svs.nii.gz'));
            tc.verifyTrue(endsWith(ds(1).ref, 'acq-press_mrsref.nii.gz'));
            tc.verifyTrue(endsWith(ds(1).w, 'acq-shortTE_mrsref.nii.gz'));
            tc.verifyTrue(endsWith(ds(1).mm, 'inv-mm_svs.nii.gz'));
            tc.verifyTrue(endsWith(ds(2).t1, 'sub-02_ses-pre_T1w.nii.gz'));
            tc.verifyEqual({ds.sub}, {'01', '02'});
            tc.verifyEqual(ds(1).ses, 'pre');
            S = readtable(rep.statFile);
            tc.verifyEqual(S.age, [30; 40]);
            tc.verifyEqual(S.group, [1; 2]);
            % participant filter
            ds2 = osp_bids2job(b, 'participant_label', {'sub-02'});
            tc.verifyEqual({ds2.sub}, {'02'});
        end

        function exampleNiftiMrs(tc)
            % NIfTI-MRS example data (_SVS / _SVS-ref naming) are recognized.
            ds = osp_bids2job(fullfile(tc.Root, 'exampledata', 'nifti-mrs'));
            tc.verifyNumElements(ds, 2);
            tc.verifyTrue(endsWith(ds(2).metab, 'sub-02_ses-01_SVS.nii.gz'));
            tc.verifyTrue(endsWith(ds(2).ref, 'sub-02_ses-01_SVS-ref.nii.gz'));
        end

        function exampleSdatNestedAnat(tc)
            % Osprey example data keep the T1 in anat/sub-XX/ (not BIDS-
            % conformant) - it must still be found
            [ds, rep] = osp_bids2job(fullfile(tc.Root, 'exampledata', 'sdat', 'UnEdited'));
            tc.verifyNumElements(ds, 2);
            tc.verifyTrue(endsWith(ds(1).t1, fullfile('anat', 'sub-01', 'sub-01_ses-01_T1w.nii.gz')));
            tc.verifyTrue(endsWith(ds(2).t1, 'sub-02_ses-01_T1w.nii.gz'));
            tc.verifyTrue(endsWith(ds(1).ref, '_ref.sdat'));
            tc.verifyTrue(any(contains(rep.messages, 'not BIDS-conformant')));
        end

        function ciRawDataFolders(tc)
            % Folder-based layout with several acquisitions per subject
            [ds, rep] = osp_bids2job(fullfile(tc.Root, 'ci', 'rawdata_CI'));
            tc.verifyNumElements(ds, 6);
            tc.verifyEqual(sort(unique(rep.acqKey)), {'hermes', 'megapress', 'press'});
            mega = ds(strcmp(rep.acqKey, 'megapress'));
            tc.verifyTrue(all(endsWith({mega.metab}, '_megapress_act_noID.sdat')));
            tc.verifyTrue(all(endsWith({mega.ref}, '_megapress_ref_noID.sdat')));
            tc.verifyEqual(unique(rep.seqType(strcmp(rep.acqKey, 'megapress'))), {'MEGA'});
            tc.verifyTrue(all(endsWith({ds.t1}, '_T1w.nii.gz')));
        end

        function bidsAppWritesLoadableJobs(tc)
            % Group-level BIDS app writes one loadable job per acquisition.
            out = fullfile(tc.Tmp, 'derivatives');
            jobs = OspreyBIDSApp(fullfile(tc.Root, 'ci', 'rawdata_CI'), out, 'group', 'acq', 'press$');
            tc.verifyNumElements(jobs, 2);   % 'press' and 'megapress'
            tc.verifyTrue(isfile(fullfile(out, 'dataset_description.json')));
            for ii = 1:numel(jobs)
                M = OspreyJob(jobs{ii}, 0, '11');
                diary off
                tc.verifyEqual(M.nDatasets, 2);
                tc.verifyEqual(numel(M.files_nii), 2);
            end
            s = jsondecode(fileread(jobs{contains(jobs, 'megapress')}));
            tc.verifyEqual(s.seqType, 'MEGA');
        end

        function bidsAppParticipantLevelWithConfig(tc)
            % Participant-level jobs apply a partial JSON configuration.
            cfg = fullfile(tc.Tmp, 'cfg.json');
            tc.touch(cfg, '{"method": "LCModel", "lolim_range": 0.2, "savePDF": 1}');
            out = fullfile(tc.Tmp, 'deriv');
            jobs = OspreyBIDSApp(fullfile(tc.Root, 'exampledata', 'nifti-mrs'), out, 'participant', 'config', cfg);
            tc.verifyNumElements(jobs, 2);
            s = jsondecode(fileread(jobs{1}));
            tc.verifyEqual(s.method, 'LCModel');
            tc.verifyEqual(s.lolim_range, 0.2);
            tc.verifyEqual(s.uplim_range, 4);
            tc.verifyEqual(s.savePDF, 1);
            tc.verifyNumElements(s.files, 1);
        end
    end
end
