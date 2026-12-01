function [MRSCont, info] = runExamplePipeline(ex, level, workDir)
%RUNEXAMPLEPIPELINE Run an Osprey example job headless into a work folder.
%   [MRSCont, INFO] = RUNEXAMPLEPIPELINE(EX, LEVEL, WORKDIR) runs the example
%   EX (an entry of exampleRegistry) at test LEVEL:
%     'parse'  - OspreyJob only
%     'noseg'  - Job, Load, Process, Fit, Coreg, Quantify, Overview (no Seg)
%     'full'   - as 'noseg' plus OspreySeg
%   The pipeline stops after EX.maxStage. Coreg/Seg only run if the job has
%   structural images and SPM12 is available.
%
%   The job file is copied to WORKDIR with outputFolder redirected to
%   WORKDIR/derivatives, so nothing is written into exampledata/. For
%   examples without data, a stub BIDS tree (EX.stubs) is created in
%   WORKDIR/data and the job's data_folder is pointed there (parse only).
%
%   INFO has fields: jobFile (the temporary copy), dataRoot, outputFolder,
%   stages (run, in order), skipped (cellstr with reasons).
%
%   See also exampleRegistry, tExampleData, exampleMetrics.

level = validatestring(level, {'parse', 'noseg', 'full'});
root  = exampleRoot();
src   = fullfile(root, 'exampledata', strrep(ex.job, '/', filesep));
assert(isfile(src), 'runExamplePipeline:noJob', 'Example job not found: %s', src);
if ~isfolder(workDir), mkdir(workDir); end

info = struct('jobFile', '', 'dataRoot', fileparts(src), ...
    'outputFolder', fullfile(workDir, 'derivatives'), 'stages', {{}}, 'skipped', {{}});

% ---- temporary job copy ---------------------------------------------------
txt = fileread(src);
if ~ex.hasData
    info.dataRoot = fullfile(workDir, 'data');
    makeStubs(info.dataRoot, ex.stubs);
    assert(~isempty(regexp(txt, '^data_folder\s*=', 'lineanchors', 'once')), ...
        'runExamplePipeline:dataFolder', 'No data_folder assignment to redirect in %s', src);
    newLine = sprintf('data_folder = ''%s'';', strrep(info.dataRoot, '''', ''''''));
    txt = regexprep(txt, '^data_folder\s*=[^\r\n]*', regexptranslate('escape', newLine), ...
        'lineanchors', 'once');
end
txt = sprintf('%s\n\n%% --- added by runExamplePipeline ---\noutputFolder = ''%s'';\n', ...
    txt, strrep(info.outputFolder, '''', ''''''));
[~, jobName] = fileparts(src);
info.jobFile = fullfile(workDir, [jobName '.m']);
fid = fopen(info.jobFile, 'w');
fwrite(fid, txt);
fclose(fid);

cleanup = onCleanup(@() diary('off')); %#ok<NASGU>

% ---- stages ----------------------------------------------------------------
MRSCont = OspreyJob(info.jobFile, 0, '11');
info.stages{end+1} = 'job';
if strcmp(level, 'parse')
    return
end
order = {'load', 'process', 'fit', 'coreg', 'seg', 'quantify', 'overview'};
last  = find(strcmp(order, ex.maxStage));
hasT1  = ~isempty(MRSCont.files_nii);
hasSPM = ~isempty(which('spm'));
for ii = 1:numel(order)
    st = order{ii};
    if ii > last
        info.skipped{end+1} = sprintf('%s (beyond maxStage ''%s'')', st, ex.maxStage);
        continue
    end
    switch st
        case 'coreg'
            if ~hasT1, continue, end
            if ~hasSPM, info.skipped{end+1} = 'coreg (SPM12 not found)'; continue, end
        case 'seg'
            if ~strcmp(level, 'full') || ~hasT1, continue, end
            if ~hasSPM, info.skipped{end+1} = 'seg (SPM12 not found)'; continue, end
    end
    switch st
        case 'load',     MRSCont = OspreyLoad(MRSCont);
        case 'process'
            MRSCont = OspreyProcess(MRSCont);
            if ~isempty(ex.afterProcess)
                MRSCont = feval(ex.afterProcess, MRSCont);
                info.stages{end+1} = 'process';
                st = ex.afterProcess;
            end
        case 'fit',      MRSCont = OspreyFit(MRSCont);
        case 'coreg',    MRSCont = OspreyCoreg(MRSCont);
        case 'seg',      MRSCont = OspreySeg(MRSCont);
        case 'quantify', MRSCont = OspreyQuantify(MRSCont);
        case 'overview', MRSCont = OspreyOverview(MRSCont);
    end
    info.stages{end+1} = st;
end
end

function makeStubs(dataRoot, stubs)
% Create empty stand-in files/folders for sub-01, sub-02 (session ses-01).
for s = {'sub-01', 'sub-02'}
    ses = fullfile(dataRoot, s{1}, 'ses-01');
    p = [s{1} '_ses-01'];
    for ii = 1:numel(stubs)
        rel = strrep(strrep(stubs{ii}, '<p>', p), '/', filesep);
        if endsWith(rel, filesep)
            d = fullfile(ses, rel);
            if ~isfolder(d), mkdir(d); end
            touch(fullfile(d, 'stub.IMA'));
        else
            touch(fullfile(ses, rel));
        end
    end
end
end

function touch(file)
d = fileparts(file);
if ~isfolder(d), mkdir(d); end
fid = fopen(file, 'w');
fclose(fid);
end
