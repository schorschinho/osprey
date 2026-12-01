classdef tJobModel < matlab.unittest.TestCase
    % Unit tests for the Osprey job model: defaults, validation, JSON/.m
    % writers, reading jobs back, and parsing with OspreyJob.
    %
    % Run with:  runtests('ci/tests')

    properties
        Tmp     % temporary folder
        Ref     % an existing file used as stand-in data
    end

    methods (TestClassSetup)
        function addOspreyToPath(tc)
            % Put Osprey on the path for the duration of the tests (if needed).
            if isempty(which('OspreyJob'))
                root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
                tc.applyFixture(matlab.unittest.fixtures.PathFixture(root, 'IncludingSubfolders', true));
            end
        end
    end

    methods (TestMethodSetup)
        function setup(tc)
            % Fresh temporary folder per test; an existing file serves as fake data.
            f = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.Tmp = f.Folder;
            tc.Ref = which('OspreySettings.m');
        end
    end

    methods
        function job = twoDatasetJob(tc, seqType)
            % Valid two-dataset job of sequence type SEQTYPE with water references.
            job = osp_jobDefaults;
            job.seqType = seqType;
            for kk = 1:2
                d = osp_jobNewDataset(sprintf('sub-0%d', kk));
                d.metab = tc.Ref;
                d.ref   = tc.Ref;
                job.datasets(kk) = d;
            end
            job = osp_jobApplySeqDefaults(job);
            job.outputFolder = fullfile(tc.Tmp, 'out');
        end

        function MRSCont = loadJob(~, file)
            % Load a job with OspreyJob without prompts and stop its diary log.
            MRSCont = OspreyJob(file, 0, '11');
            diary off
        end
    end

    methods (Test)
        function defaultsAreValidExceptRequired(tc)
            % Defaults only lack datasets and an output folder; default model
            % procedures exist.
            job = osp_jobDefaults;
            iss = osp_jobValidate(job);
            errs = {iss(strcmp({iss.severity}, 'error')).message};
            tc.verifyTrue(any(contains(errs, 'at least one dataset')));
            tc.verifyTrue(any(contains(errs, 'output folder')));
            tc.verifyTrue(all(cellfun(@isfile, job.ModelProcedure.metab)));
        end

        function jsonRoundTripUnedited(tc)
            % JSON written for an unedited job loads in OspreyJob and reads back
            % identically.
            job  = tc.twoDatasetJob('unedited');
            file = fullfile(tc.Tmp, 'unedited.json');
            osp_writeJobJSON(job, file);
            % valid, escaped JSON with native types
            s = jsondecode(fileread(file));
            tc.verifyClass(s.ECCmetab, 'double');
            tc.verifyEqual(s.files{1}, tc.Ref);
            M = tc.loadJob(file);
            tc.verifyEqual(M.opts.fit.method, 'Osprey_gLCM');
            tc.verifyEqual(M.opts.fit.range, [0.5 4]);
            tc.verifyEqual(numel(M.files), 2);
            tc.verifyEqual(numel(M.files_ref), 2);
            tc.verifyEqual(M.opts.editTarget, {'none'});
            tc.verifyEqual(M.opts.fit.ModelProcedure.metab, job.ModelProcedure.metab);
            % read back into a job specification
            back = osp_readJobToSpec(file);
            back.jobName = job.jobName;
            tc.verifyEqual(osp_writeJobJSON(back), osp_writeJobJSON(job));
        end

        function jsonRoundTripEdited(tc)
            % MEGA/HERMES/HERCULES jobs keep editing targets, model procedures and MM3.
            for seq = {'MEGA', 'HERMES', 'HERCULES'}
                job  = tc.twoDatasetJob(seq{1});
                file = fullfile(tc.Tmp, [seq{1} '.json']);
                osp_writeJobJSON(job, file);
                M = tc.loadJob(file);
                tc.verifyEqual(M.opts.editTarget, job.editTarget, seq{1});
                tc.verifyEqual(numel(M.opts.fit.ModelProcedure.metab), 2 + ~strcmp(seq{1}, 'MEGA'), seq{1});
                tc.verifyEqual(M.opts.fit.coMM3, job.MM3coModel, seq{1});
            end
        end

        function mExportLoads(tc)
            % The .m export (with segmentation and GAP) loads and reads back identically.
            job = tc.twoDatasetJob('MEGA');
            job.datasets(1).seg = {tc.Ref, tc.Ref, tc.Ref};
            job.datasets(2).seg = {tc.Ref, tc.Ref, tc.Ref};
            job.GAP.diff1 = [1.2 1.95];
            file = fullfile(tc.Tmp, 'megaJob.m');
            osp_writeJobM(job, file);
            M = tc.loadJob(file);
            tc.verifyEqual(M.opts.editTarget, {'GABA'});
            tc.verifyEqual(size(M.files_seg), [1 2]);
            tc.verifyEqual(numel(M.files_seg{2}), 3);
            tc.verifyEqual(M.opts.fit.GAP.diff1, [1.2 1.95]);
            back = osp_readJobToSpec(file);
            back.jobName = job.jobName;
            tc.verifyEqual(osp_writeJobJSON(back), osp_writeJobJSON(job));
        end

        function lcmodelAndOptions(tc)
            % LCModel jobs: forced .RAW export, basis set, per-dataset ECC,
            % exportParams and 4D segmentation.
            job = tc.twoDatasetJob('unedited');
            job.method = 'LCModel';
            job.basisSet = tc.Ref;
            job.ECCmetab = [1 0];
            job.exportParams = tc.Tmp;
            job.datasets(1).seg = {tc.Ref};
            job.datasets(2).seg = {tc.Ref};
            file = fullfile(tc.Tmp, 'lcm.json');
            osp_writeJobJSON(job, file);
            M = tc.loadJob(file);
            tc.verifyEqual(M.opts.saveLCM, 1);
            tc.verifyEqual(M.opts.fit.basisSetFile, tc.Ref);
            tc.verifyEqual(M.opts.ECC.raw, [1 0]);
            tc.verifyEqual(M.opts.exportParams.flag, 1);
            tc.verifyEqual(M.files_seg{1}, {tc.Ref});
        end

        function legacyStringJson(tc)
            % JSON as written by the Osprey 2.x job GUI: string values and
            % unescaped Windows-style backslashes
            out  = fullfile(tc.Tmp, 'legacyOut');
            txt  = sprintf(['{"seqType": "MEGA", "dataScenario": "invivo", "MM3coModel": "3to2MM", "FWHMMM3co": "", ' ...
                '"SpecReg": "RobSpecReg", "SubSpecAlignment": "L2Norm", "UnstableWater": "0", "saveLCM": "1", ' ...
                '"savejMRUI": "0", "saveVendor": "0", "saveNII": "0", "savePDF": "0", "method": "Osprey_gLCM", ' ...
                '"ECCmetab": "1", "ECCmm": "1", "includeMetabs": ["default"], "style": "Separate", ' ...
                '"lolim_range": "0.5", "uplim_range": "4.0", "lolim_rangew": "2.0", "uplim_rangew": "7.4", ' ...
                '"bLineKnotSpace": "0.4", "fitMM": "1", "files": ["%s"], "file_stat": [""], "outputFolder": ["%s"]}'], ...
                tc.Ref, out);
            file = fullfile(tc.Tmp, 'legacy.json');
            fid = fopen(file, 'w'); fwrite(fid, txt); fclose(fid);
            M = tc.loadJob(file);
            tc.verifyEqual(M.files{1}, tc.Ref);
            tc.verifyEqual(M.outputFolder, out);
            tc.verifyEqual(M.opts.saveLCM, 1);
            tc.verifyEqual(M.opts.fit.FWHMcoMM3, 14);
            tc.verifyEqual(M.opts.editTarget, {'GABA'});   % sequence default
            tc.verifyEqual(M.opts.fit.range, [0.5 4]);
        end

        function legacyFitMethodIsRejected(tc)
            % The legacy 'Osprey' model must be rejected for .json and .m jobs
            job = tc.twoDatasetJob('unedited');
            s = jsondecode(osp_writeJobJSON(job));
            s.method = 'Osprey';
            s = rmfield(s, 'ModelProcedure');
            jfile = fullfile(tc.Tmp, 'legacyMethod.json');
            fid = fopen(jfile, 'w'); fwrite(fid, jsonencode(s)); fclose(fid);
            tc.verifyError(@() OspreyJob(jfile, 0, '11'), 'OspreyJob:legacyFitMethod');
            mtxt = strrep(osp_writeJobM(job), 'opts.fit.method               = ''Osprey_gLCM''', ...
                                              'opts.fit.method               = ''Osprey''');
            mfile = fullfile(tc.Tmp, 'legacyMethod.m');
            fid = fopen(mfile, 'w'); fwrite(fid, mtxt); fclose(fid);
            tc.verifyError(@() OspreyJob(mfile, 0, '11'), 'OspreyJob:legacyFitMethod');
            job.method = 'Osprey';
            iss = osp_jobValidate(job);
            tc.verifyTrue(any(strcmp({iss.severity}, 'error') & contains({iss.message}, 'no longer supported')));
            % a job without any method defaults to gLCM
            s = rmfield(s, 'method');
            fid = fopen(jfile, 'w'); fwrite(fid, jsonencode(s)); fclose(fid);
            M = tc.loadJob(jfile);
            tc.verifyEqual(M.opts.fit.method, 'Osprey_gLCM');
        end

        function validationCatchesInconsistentLists(tc)
            % Partially filled file roles and wrong segmentation counts are errors.
            job = tc.twoDatasetJob('unedited');
            job.datasets(2).ref = '';
            job.datasets(1).seg = {'a', 'b'};
            iss = osp_jobValidate(job, false);
            msgs = {iss(strcmp({iss.severity}, 'error')).message};
            tc.verifyTrue(any(contains(msgs, 'Water reference')));
            tc.verifyTrue(any(contains(msgs, 'segmentation')));
        end

        function validationGLCMCounts(tc)
            % Missing gLCM model procedures (spectra, MM) are reported.
            job = tc.twoDatasetJob('HERMES');
            job.ModelProcedure.metab = job.ModelProcedure.metab(1);
            iss = osp_jobValidate(job);
            tc.verifyTrue(any(strcmp({iss.severity}, 'warning') & contains({iss.message}, 'Expected 3')));
            job.datasets(1).mm = tc.Ref; job.datasets(2).mm = tc.Ref;
            iss = osp_jobValidate(job);
            tc.verifyTrue(any(contains({iss.message}, 'MM spectrum')));
        end

        function modelProcedureByName(tc)
            % Model procedures given by file name only are resolved
            job = tc.twoDatasetJob('unedited');
            s = jsondecode(osp_writeJobJSON(job));
            s.ModelProcedure = struct('metab', {{'3Step_Spline_invivo_Reg_Optim_Full_soft_constraint.json'}});
            file = fullfile(tc.Tmp, 'byname.json');
            fid = fopen(file, 'w'); fwrite(fid, jsonencode(s)); fclose(fid);
            M = tc.loadJob(file);
            tc.verifyTrue(isfile(M.opts.fit.ModelProcedure.metab{1}));
            tc.verifyTrue(isfile(M.opts.fit.ModelProcedure.ref{1}));   % default filled in
        end

        function missingModelProcedureErrorsEarly(tc)
            % A model procedure that does not exist is reported by OspreyJob
            % (not deep inside the fit); an all-empty slot (e.g. from
            % which() on a missing file) falls back to the defaults.
            job = tc.twoDatasetJob('MEGA');
            s = jsondecode(osp_writeJobJSON(job));
            s.ModelProcedure.metab = {s.ModelProcedure.metab{1}; 'doesNotExist_MEGA-PRESS-diff1.json'};
            file = fullfile(tc.Tmp, 'missingMP.json');
            fid = fopen(file, 'w'); fwrite(fid, jsonencode(s)); fclose(fid);
            tc.verifyError(@() OspreyJob(file, 0, '11'), 'OspreyJob:missingModelProcedure');
            diary off
            mtxt = [osp_writeJobM(job) newline ...
                'opts.fit.ModelProcedure.metab = {which(''doesNotExist_off.json''), which(''doesNotExist_diff1.json'')};' newline];
            mfile = fullfile(tc.Tmp, 'missingMP.m');
            fid = fopen(mfile, 'w'); fwrite(fid, mtxt); fclose(fid);
            M = tc.verifyWarning(@() tc.loadJob(mfile), 'OspreyJob:emptyModelProcedure');
            tc.verifyNumElements(M.opts.fit.ModelProcedure.metab, 2);
            tc.verifyTrue(all(cellfun(@isfile, M.opts.fit.ModelProcedure.metab)));
        end
    end
end
