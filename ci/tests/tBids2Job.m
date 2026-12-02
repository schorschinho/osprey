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

        function b = multiEchoTree(tc, refLayout)
            % Stub BIDS tree: 2 subjects, 4 regions (voi-) x 2 echo times
            % (echo-1: TE 35 ms, echo-2: TE 80 ms), one T1w per session.
            % refLayout 'perEcho': one reference per region and echo;
            % 'perVoi': one reference (TE 35 ms) per region.
            b = fullfile(tc.Tmp, ['multiecho_' refLayout]);
            te = [0.035 0.080];
            for s = {'01', '02'}
                pre = ['sub-' s{1} '_ses-01_'];
                mrs = fullfile(b, ['sub-' s{1}], 'ses-01', 'mrs');
                for v = {'pcc', 'acc', 'dlpfc', 'occ'}
                    for e = 1:2
                        f = fullfile(mrs, sprintf('%svoi-%s_echo-%d_svs', pre, v{1}, e));
                        tc.touch([f '.sdat']);
                        tc.touch([f '.json'], sprintf('{"EchoTime": %g}', te(e)));
                        if strcmp(refLayout, 'perEcho')
                            f = fullfile(mrs, sprintf('%svoi-%s_echo-%d_mrsref', pre, v{1}, e));
                            tc.touch([f '.sdat']);
                            tc.touch([f '.json'], sprintf('{"EchoTime": %g}', te(e)));
                        end
                    end
                    if strcmp(refLayout, 'perVoi')
                        f = fullfile(mrs, sprintf('%svoi-%s_mrsref', pre, v{1}));
                        tc.touch([f '.sdat']);
                        tc.touch([f '.json'], sprintf('{"EchoTime": %g}', te(1)));
                    end
                end
                tc.touch(fullfile(b, ['sub-' s{1}], 'ses-01', 'anat', [pre 'T1w.nii.gz']));
            end
            tc.touch(fullfile(b, 'participants.tsv'), sprintf('participant_id\tage\nsub-01\t30\nsub-02\t40\n'));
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
            % NIfTI-MRS example data (_svs / _mrsref naming) are recognized.
            ds = osp_bids2job(fullfile(tc.Root, 'exampledata', 'nifti-mrs'));
            tc.verifyNumElements(ds, 2);
            tc.verifyTrue(endsWith(ds(2).metab, 'sub-02_ses-01_svs.nii.gz'));
            tc.verifyTrue(endsWith(ds(2).ref, 'sub-02_ses-01_mrsref.nii.gz'));
        end

        function exampleDataAreBidsConformant(tc)
            % All example datasets with data use the BIDS layout: no nested
            % anat folders, every dataset has a T1w (except NIfTI-MRS).
            ex = fullfile(tc.Root, 'exampledata');
            roots = {fullfile('sdat', 'UnEdited'), fullfile('sdat', 'MEGA'), ...
                     fullfile('sdat', 'UnEdited_with_MM_data'), fullfile('twix', 'UnEdited'), 'nifti-mrs'};
            for ii = 1:numel(roots)
                r = fullfile(ex, roots{ii});
                tc.verifyTrue(isfile(fullfile(r, 'dataset_description.json')), roots{ii});
                tc.verifyTrue(isfile(fullfile(r, 'participants.tsv')), roots{ii});
                [ds, rep] = osp_bids2job(r);
                tc.verifyNumElements(ds, 2, roots{ii});
                tc.verifyFalse(any(contains(rep.messages, 'not BIDS-conformant')), roots{ii});
                if ~strcmp(roots{ii}, 'nifti-mrs')
                    tc.verifyTrue(all(~cellfun(@isempty, {ds.t1})), roots{ii});
                end
            end
            % MEGA: the short-TE water is picked up as quantification water
            ds = osp_bids2job(fullfile(ex, 'sdat', 'MEGA'));
            tc.verifyTrue(all(endsWith({ds.w}, '_acq-shortTE_mrsref.sdat')));
            % MM data: metabolite-nulled scan and its reference
            ds = osp_bids2job(fullfile(ex, 'sdat', 'UnEdited_with_MM_data'));
            tc.verifyTrue(all(endsWith({ds.mm}, '_acq-press_inv-600_svs.SDAT')));
            tc.verifyTrue(all(endsWith({ds.mm_ref}, '_acq-press_inv-600_mrsref.SDAT')));
        end

        function nestedAnatIsFound(tc)
            % Non-BIDS layout with the T1 in anat/sub-XX/ - still found, but
            % reported as not BIDS-conformant
            b = fullfile(tc.Tmp, 'nested');
            for s = {'01', '02'}
                ses = fullfile(b, ['sub-' s{1}], 'ses-01');
                tc.touch(fullfile(ses, 'mrs', ['sub-' s{1} '_ses-01_press'], ['sub-' s{1} '_PRESS_35_act.sdat']));
                tc.touch(fullfile(ses, 'mrs', ['sub-' s{1} '_ses-01_press-ref'], ['sub-' s{1} '_PRESS_35_ref.sdat']));
                tc.touch(fullfile(ses, 'anat', ['sub-' s{1}], ['sub-' s{1} '_ses-01_T1w.nii.gz']));
            end
            [ds, rep] = osp_bids2job(b);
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

        function multiEchoMultiVoi(tc)
            % One dataset per region and echo; echo- separates jobs, voi-
            % does not. echo-2 gets the echo-1 reference as short-TE water.
            [ds, rep] = osp_bids2job(tc.multiEchoTree('perEcho'));
            tc.verifyNumElements(ds, 16);
            tc.verifyEqual(unique(rep.acqKey), {'echo-1', 'echo-2'});
            tc.verifyEqual(rep.echoTime(strcmp(rep.acqKey, 'echo-2')), repmat(0.080, 1, 8), 'AbsTol', 1e-9);
            for ii = 1:numel(ds)
                key = rep.datasetKey{ii};                  % e.g. 'voi-pcc_echo-2'
                tc.verifyTrue(endsWith(ds(ii).metab, [key '_svs.sdat']), ds(ii).label);
                tc.verifyTrue(endsWith(ds(ii).ref, [key '_mrsref.sdat']), ds(ii).label);
                tc.verifyTrue(endsWith(ds(ii).t1, ['sub-' ds(ii).sub '_ses-01_T1w.nii.gz']), ds(ii).label);
                if endsWith(key, 'echo-2')
                    tc.verifyTrue(endsWith(ds(ii).w, [strrep(key, 'echo-2', 'echo-1') '_mrsref.sdat']), ds(ii).label);
                else
                    tc.verifyEmpty(ds(ii).w, ds(ii).label);
                end
            end
            tc.verifyEmpty(rep.unmatched);
            % 'acq' filter also matches the dataset key
            tc.verifyNumElements(osp_bids2job(tc.multiEchoTree('perEcho'), 'acq', 'voi-pcc'), 4);
        end

        function shortTEWaterOff(tc)
            % Without the short-TE water option, no reference becomes files_w.
            ds = osp_bids2job(tc.multiEchoTree('perEcho'), 'shortTEWater', 'off');
            tc.verifyNumElements(ds, 16);
            tc.verifyTrue(all(cellfun(@isempty, {ds.w})));
            tc.verifyTrue(all(~cellfun(@isempty, {ds.ref})));
        end

        function perVoiReference(tc)
            % A reference without echo- is attached to both echoes of its region.
            [ds, rep] = osp_bids2job(tc.multiEchoTree('perVoi'));
            tc.verifyNumElements(ds, 16);
            for ii = 1:numel(ds)
                voi = regexp(rep.datasetKey{ii}, 'voi-[a-z]+', 'match', 'once');
                tc.verifyTrue(endsWith(ds(ii).ref, [voi '_mrsref.sdat']), ds(ii).label);
            end
            tc.verifyTrue(all(cellfun(@isempty, {ds.w})));
            tc.verifyEmpty(rep.messages);
        end

        function bidsAppSplitsByEcho(tc)
            % Group-level BIDS app: one job per echo with all regions.
            out = fullfile(tc.Tmp, 'deriv');
            jobs = OspreyBIDSApp(tc.multiEchoTree('perEcho'), out, 'group');
            tc.verifyNumElements(jobs, 2);
            tc.verifyTrue(endsWith(jobs{1}, fullfile('echo-1', 'OspreyJob_echo_1.json')));
            tc.verifyTrue(endsWith(jobs{2}, fullfile('echo-2', 'OspreyJob_echo_2.json')));
            for ii = 1:2
                s = jsondecode(fileread(jobs{ii}));
                tc.verifyNumElements(s.files, 8);
                tc.verifyNumElements(s.files_nii, 8);
                tc.verifyEqual(isfield(s, 'files_w') && ~isempty(s.files_w), ii == 2);
                % no statistics file unless requested (not part of BIDS)
                tc.verifyTrue(~isfield(s, 'file_stat') || isempty(s.file_stat));
            end
            tc.verifyEmpty(dir(fullfile(out, '**', '*_stat.csv')));
            % on request: one row per dataset of the job
            jobs = OspreyBIDSApp(tc.multiEchoTree('perEcho'), out, 'group', 'statFile', 'on');
            s = jsondecode(fileread(jobs{2}));
            S = readtable(s.file_stat);
            tc.verifyEqual(S.age, [30; 30; 30; 30; 40; 40; 40; 40]);
        end

        function bidsAppRelativePathsBecomeAbsolute(tc)
            % Relative bids_dir / output_dir: all job paths are absolute.
            b = tc.multiEchoTree('perVoi');
            [parent, name] = fileparts(b);
            tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(parent));
            jobs = OspreyBIDSApp(fullfile('.', name), fullfile(name, '..', 'derivRel'), 'group', 'statFile', 'on');
            isAbs = @(p) startsWith(p, {'/', '\'}) || ~isempty(regexp(p, '^[A-Za-z]:[\\/]', 'once'));
            for ii = 1:numel(jobs)
                tc.verifyTrue(isAbs(jobs{ii}), jobs{ii});
                s = jsondecode(fileread(jobs{ii}));
                f = fieldnames(s);
                f = f(startsWith(f, 'files'));
                tc.verifyTrue(any(strcmp(f, 'files_nii')));
                files = {};
                for ff = 1:numel(f)
                    files = [files; cellstr(s.(f{ff}))]; %#ok<AGROW>
                end
                tc.verifyTrue(all(cellfun(@isfile, files)));
                paths = [files; {s.outputFolder}; {s.file_stat}];
                for pp = 1:numel(paths)
                    tc.verifyTrue(isAbs(paths{pp}), paths{pp});
                    tc.verifyFalse(contains(paths{pp}, [filesep '..' filesep]), paths{pp});
                    tc.verifyFalse(contains(paths{pp}, [filesep '.' filesep]), paths{pp});
                end
            end
            tc.verifyTrue(startsWith(jobs{1}, osp_jobAbsPath(fullfile(tc.Tmp, 'derivRel'))));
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
