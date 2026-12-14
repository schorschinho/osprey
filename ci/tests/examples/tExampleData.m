classdef tExampleData < matlab.unittest.TestCase
    % Tests that run the example job files in exampledata/.
    %
    % Test methods are tagged by level (select with runExampleTests or
    % 'Tag' in runtests/TestSuite):
    %   'Parse'  all 17 example jobs are parsed by OspreyJob (seconds each);
    %            jobs without shipped data are parsed against a stub BIDS tree
    %   'NoSeg'  examples with data: Job -> Load -> Process -> Fit -> Coreg ->
    %            Quantify -> Overview (minutes each; Coreg needs SPM12)
    %   'Full'   as 'NoSeg' plus OspreySeg (slow; needs SPM12)
    % After a pipeline run, key results (exampleMetrics) are compared with
    % ci/tests/examples/references/<example>_<level>.json if that exists.
    %
    % See also runExampleTests, exampleRegistry, updateExampleReferences.

    properties (TestParameter)
        Example     = exampleRegistry('all');
        DataExample = exampleRegistry('data');
    end

    properties
        Root
        Work
    end

    methods (TestClassSetup)
        function useThisCheckout(tc)
            % Make sure this checkout's Osprey (and its exampledata) shadows
            % any other Osprey checkout/worktree on the path.
            tc.Root = exampleRoot();
            if ~startsWith(which('OspreyJob'), tc.Root, 'IgnoreCase', ispc)
                tc.applyFixture(matlab.unittest.fixtures.PathFixture(tc.Root, 'IncludingSubfolders', true));
            end
            tc.fatalAssertTrue(startsWith(which('OspreyJob'), tc.Root, 'IgnoreCase', ispc), ...
                sprintf('OspreyJob does not resolve inside %s', tc.Root));
            tc.fatalAssertTrue(startsWith(which(fullfile('exampledata', 'sdat', 'UnEdited', 'jobSDAT.m')), ...
                tc.Root, 'IgnoreCase', ispc), 'exampledata of another checkout shadows this one');
            ws = warning;
            tc.addTeardown(@() warning(ws));   % OspreyJob switches all warnings off
            tc.addTeardown(@() close('all', 'force'));
        end
    end

    methods (TestMethodSetup)
        function freshWorkFolder(tc)
            f = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.Work = f.Folder;
            tc.addTeardown(@() diary('off'));
        end
    end

    methods (Test, TestTags = {'Parse'})
        function parseJob(tc, Example)
            [M, info] = runExamplePipeline(Example, 'parse', tc.Work);
            tc.verifyEqual(M.flags.didJob, 1);
            tc.verifyEqual(M.nDatasets, Example.nDatasets, 'number of datasets');
            tc.verifyEqual(M.opts.fit.method, Example.method);
            tc.verifyTrue(tc.seqFlag(M, Example.seqType), sprintf('seqType should be %s', Example.seqType));
            tc.verifyEqual(M.outputFolder, info.outputFolder);
            if strcmp(Example.method, 'Osprey_gLCM')
                mp = M.opts.fit.ModelProcedure;
                for f = {'metab', 'ref', 'w', 'mm'}
                    if isfield(mp, f{1}) && ~isempty(mp.(f{1}))
                        tc.verifyTrue(all(cellfun(@isfile, cellstr(mp.(f{1})))), ...
                            sprintf('model procedure ''%s'' file(s) missing', f{1}));
                    end
                end
                def = osp_jobDefaultModelProcedure(Example.seqType, M.opts.editTarget, ~isempty(M.files_mm));
                % HERCULES jobs may add the optional edit-off-off ('A') procedure
                nExtra = any(contains(cellstr(mp.metab), 'HERCULES-A_'));
                tc.verifyNumElements(cellstr(mp.metab), numel(def.metab) + nExtra, ...
                    'one metabolite model procedure per modeled spectrum (as in the defaults)');
            end
            if Example.hasData
                tc.verifyFileListsExist(M);
            end
            if Example.compareBids
                tc.verifyMatchesBidsScanner(M, info.dataRoot);
            end
        end
    end

    methods (Test, TestTags = {'NoSeg'})
        function pipelineNoSeg(tc, DataExample)
            tc.runPipeline(DataExample, 'noseg');
        end
    end

    methods (Test, TestTags = {'Full'})
        function pipelineFull(tc, DataExample)
            if ~isempty(osp_bids2jobT1(DataExample)) && isempty(which('spm'))
                tc.assumeFail('SPM12 is not on the path - segmentation cannot run.');
            end
            tc.runPipeline(DataExample, 'full');
        end
    end

    methods
        function runPipeline(tc, ex, level)
            [M, info] = runExamplePipeline(ex, level, tc.Work);
            for s = info.skipped
                tc.log(1, sprintf('%s: skipped %s', ex.name, s{1}));
            end
            tc.verifyEqual(M.flags.didLoad, 1);
            tc.verifyEqual(M.flags.didProcess, 1);
            % processed spectra and quality measures
            tc.verifyNumElements(M.processed.metab, ex.nDatasets);
            QM = M.QM.tables;
            tc.verifyEqual(height(QM), ex.nDatasets);
            snr = QM{:, contains(QM.Properties.VariableNames, 'SNR')};
            tc.verifyTrue(all(isfinite(snr(:)) & snr(:) > 0), 'SNR must be finite and positive');
            if any(strcmp(info.stages, 'coreg')), tc.verifyEqual(M.flags.didCoreg, 1); end
            if any(strcmp(info.stages, 'seg')),   tc.verifyEqual(M.flags.didSeg, 1); end
            if strcmp(level, 'full') && ~isempty(M.files_nii)
                tc.verifyTrue(any(strcmp(info.stages, 'seg')), 'segmentation did not run');
            end
            if ~strcmp(ex.maxStage, 'overview')
                tc.log(1, sprintf('%s: tested up to %s (%s)', ex.name, ex.maxStage, ex.note));
                return
            end
            tc.verifyEqual(M.flags.didFit, 1);
            tc.verifyEqual(M.flags.didQuantify, 1);
            tc.verifyEqual(M.flags.didOverview, 1);
            out = info.outputFolder;
            tc.verifyTrue(isfile(fullfile(out, M.outputFile)), 'MRSCont .mat not saved');
            tc.verifyTrue(isfile(fullfile(out, 'QM_processed_spectra.tsv')));
            metrics = exampleMetrics(out);
            q = metrics(contains({metrics.name}, '_tCr_'));
            tc.verifyNotEmpty(q, 'no tCr-ratio quantification table written');
            for k = 1:numel(q)
                tc.verifyTrue(all(isfinite(q(k).values)), sprintf('%s is not finite', q(k).name));
            end
            tc.verifyReference(ex, level, metrics);
        end

        function verifyReference(tc, ex, level, metrics)
            file = exampleReferenceFile(ex.name, level);
            if ~isfile(file)
                tc.log(1, sprintf('%s: no reference results stored (%s) - only sanity checks were run.', ex.name, file));
                return
            end
            ref = readExampleReference(file);
            names = {metrics.name};
            for k = 1:numel(ref.metrics)
                r = ref.metrics(k);
                j = find(strcmp(names, r.name), 1);
                if isempty(j)
                    tc.verifyFail(sprintf('metric %s missing from the results', r.name));
                    continue
                end
                relTol = r.relTol; if isnan(relTol), relTol = ref.defaultRelTol; end
                absTol = r.absTol; if isnan(absTol), absTol = ref.defaultAbsTol; end
                tc.verifyEqual(metrics(j).values, r.values, 'RelTol', relTol, 'AbsTol', absTol, ...
                    sprintf('%s differs from reference %s', r.name, file));
            end
        end

        function verifyFileListsExist(tc, M)
            for f = {'files', 'files_ref', 'files_w', 'files_mm', 'files_mm_ref', 'files_nii'}
                list = tc.flatten(M.(f{1}));
                ok = cellfun(@(x) isfile(x) || isfolder(x), list);
                tc.verifyTrue(all(ok), sprintf('%s: missing %s', f{1}, strjoin(list(~ok), ', ')));
            end
        end

        function verifyMatchesBidsScanner(tc, M, dataRoot)
            % The .m job and osp_bids2job must pick up the same files.
            ds = osp_bids2job(dataRoot);
            map = {'files', 'metab'; 'files_ref', 'ref'; 'files_w', 'w'; ...
                   'files_mm', 'mm'; 'files_mm_ref', 'mm_ref'; 'files_nii', 't1'};
            norm = @(c) cellfun(@(x) char(java.io.File(x).getCanonicalPath()), c, 'UniformOutput', false);
            for ii = 1:size(map, 1)
                fromJob  = M.(map{ii, 1});
                fromBids = {ds.(map{ii, 2})};
                if all(cellfun(@isempty, fromBids)), fromBids = {}; end
                tc.verifyEqual(norm(fromJob(:)'), norm(fromBids(:)'), ...
                    sprintf('%s differs from osp_bids2job(%s)', map{ii, 1}, dataRoot));
            end
        end
    end

    methods (Static)
        function tf = seqFlag(M, seqType)
            switch seqType
                case 'unedited', tf = M.flags.isUnEdited == 1;
                case 'MEGA',     tf = M.flags.isMEGA == 1;
                case 'HERMES',   tf = M.flags.isHERMES == 1;
                case 'HERCULES', tf = M.flags.isHERCULES == 1;
                otherwise,       tf = false;
            end
        end

        function list = flatten(c)
            % Flatten a file list whose entries may be cells (multi-scan)
            list = {};
            for ii = 1:numel(c)
                if iscell(c{ii})
                    list = [list, tExampleData.flatten(c{ii})]; %#ok<AGROW>
                elseif ~isempty(c{ii})
                    list{end+1} = char(c{ii}); %#ok<AGROW>
                end
            end
        end
    end
end

function t1 = osp_bids2jobT1(ex)
% T1 images of an example's data (empty if none), without running OspreyJob.
t1 = {};
if ex.hasData
    ds = osp_bids2job(fileparts(fullfile(exampleRoot(), 'exampledata', strrep(ex.job, '/', filesep))));
    t1 = {ds.t1};
    t1 = t1(~cellfun(@isempty, t1));
end
end
