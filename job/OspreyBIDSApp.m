function [jobFiles, MRSCont] = OspreyBIDSApp(bids_dir, output_dir, analysis_level, varargin)
%% [jobFiles, MRSCont] = OspreyBIDSApp(bids_dir, output_dir, analysis_level, Name, Value, ...)
%   BIDS-App style entry point for Osprey. Scans a BIDS dataset for MRS
%   data (osp_bids2job), creates Osprey JSON job files in the output
%   (derivatives) folder, and optionally runs the full Osprey pipeline on
%   them (RunOspreyJob).
%
%   Follows the BIDS-Apps calling convention
%       <app> bids_dir output_dir analysis_level [options]
%   so that it can be compiled into a standalone executable / container.
%
%   INPUTS:
%       bids_dir       = root of the BIDS dataset
%       output_dir     = output (derivatives) folder. Default ('' or []):
%                        <bids_dir>/derivatives/osprey
%       analysis_level = 'group' (default): one job containing all
%                        participants (enables group statistics in
%                        OspreyOverview), or
%                        'participant': one job per participant.
%                        In both cases, different MRS acquisitions (e.g.
%                        PRESS and MEGA-PRESS, or echo-1 and echo-2)
%                        yield separate jobs. Scans of different regions
%                        (voi-) or runs (run-) of one acquisition are
%                        datasets of the same job.
%
%   Name-Value options:
%       'participant_label' : cellstr of participants (with/without 'sub-')
%       'session_label'     : cellstr of sessions (with/without 'ses-')
%       'acq'               : regular expression selecting acquisitions
%       'config'            : JSON file with Osprey options to apply on top
%                             of the defaults (any key of a JSON job file,
%                             e.g. {"method": "LCModel", "basisSetFile": ...}),
%                             or an Osprey job specification struct
%       'seqType'           : force the sequence type (default: inferred
%                             from file names, 'unedited' if unknown)
%       'editTarget'        : force the editing target(s), e.g. {'GABA'}
%       'jobName'           : base name of the job files (default 'OspreyJob')
%       'run'               : true to run Osprey on the created jobs
%                             (default false)
%       'rules'             : classification rules passed to osp_bids2job
%       'shortTEWater'      : 'on' (default) or 'off': use the water
%                             reference with the shortest echo time as
%                             short-TE water (files_w), see osp_bids2job
%       'statFile'          : 'off' (default) or 'on': write a statistics
%                             file <job>_stat.csv (job.file_stat, used by
%                             the Overview group statistics) from
%                             participants.tsv. Not part of BIDS.
%
%   OUTPUTS:
%       jobFiles = cellstr of created JSON job files
%       MRSCont  = cell array of Osprey containers (only if 'run' is true)
%
%   EXAMPLES:
%       % Create a group-level job for all MEGA-PRESS data:
%       OspreyBIDSApp('/data/study', '', 'group', 'acq', 'mega');
%       % Process participant sub-01 with custom fitting settings:
%       OspreyBIDSApp('/data/study', '/data/out', 'participant', ...
%                     'participant_label', {'01'}, 'config', 'fit.json', 'run', true);
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

if nargin < 2, output_dir = ''; end
if nargin < 3 || isempty(analysis_level), analysis_level = 'group'; end
p = inputParser;
p.addParameter('participant_label', {});
p.addParameter('session_label', {});
p.addParameter('acq', '');
p.addParameter('config', []);
p.addParameter('seqType', '');
p.addParameter('editTarget', {});
p.addParameter('jobName', 'OspreyJob');
p.addParameter('run', false);
p.addParameter('rules', struct);
p.addParameter('shortTEWater', 'on');
p.addParameter('statFile', 'off');
p.parse(varargin{:});
opt = p.Results;
if ischar(opt.run) || isstring(opt.run)   % e.g. from a compiled command line
    opt.run = any(strcmpi(char(opt.run), {'1', 'true', 'yes'}));
end
if ischar(opt.statFile) || isstring(opt.statFile)
    opt.statFile = any(strcmpi(char(opt.statFile), {'on', '1', 'true', 'yes'}));
end
opt.statFile = logical(opt.statFile);

% Absolute paths, so that the job files do not depend on the current folder
bids_dir = osp_jobAbsPath(bids_dir);
if isempty(output_dir)
    output_dir = fullfile(bids_dir, 'derivatives', 'osprey');
end
output_dir = char(output_dir);
if ~isfolder(output_dir)
    mkdir(output_dir);   % create first, so that '..' etc. can be resolved
end
output_dir = osp_jobAbsPath(output_dir);
analysis_level = lower(char(analysis_level));
if ~any(strcmp(analysis_level, {'participant', 'group'}))
    error('OspreyBIDSApp:level', 'analysis_level must be ''participant'' or ''group''.');
end

%%% 1. Scan the BIDS dataset
[datasets, report] = osp_bids2job(bids_dir, 'participant_label', opt.participant_label, ...
    'session_label', opt.session_label, 'acq', opt.acq, 'rules', opt.rules, ...
    'shortTEWater', opt.shortTEWater);
for mm = 1:numel(report.messages)
    fprintf('[OspreyBIDSApp] %s\n', report.messages{mm});
end
if isempty(datasets)
    error('OspreyBIDSApp:noData', 'No MRS data found in %s.', bids_dir);
end
fprintf('[OspreyBIDSApp] Found %d MRS dataset(s) in %s.\n', numel(datasets), bids_dir);

%%% 2. Base job specification (defaults + config)
base = osp_jobDefaults;
cfgFields = {};   % options explicitly set by the configuration
if ~isempty(opt.config)
    if isstruct(opt.config)
        cfgFields = fieldnames(opt.config);
        for ii = 1:numel(cfgFields)
            base.(cfgFields{ii}) = opt.config.(cfgFields{ii});
        end
    else
        base = osp_readJobToSpec(char(opt.config), base);
        cfgFields = fieldnames(osp_readJobJSON(char(opt.config)));
    end
end
cfgHas = @(f) any(strcmp(cfgFields, f));
if strcmp(base.method, 'Osprey')
    error('OspreyBIDSApp:legacyFitMethod', ['The legacy fitting method ''Osprey'' is no longer supported. ' ...
        'Use "method": "Osprey_gLCM" (default) or "LCModel" in the configuration.']);
end

%%% 3. Split into jobs: per acquisition (and per participant)
acqKeys = report.acqKey;
% datasets without an acquisition key are grouped as 'mrs'
acqKeys(cellfun(@isempty, acqKeys)) = {'mrs'};
% unique acquisitions; kIdx(i) = acquisition of dataset i
[uKeys, ~, kIdx] = unique(acqKeys, 'stable');
jobFiles = {};
MRSCont  = {};
writeDerivativeDescription(output_dir, bids_dir);
for kk = 1:numel(uKeys)
    sel = find(kIdx == kk);
    if strcmp(analysis_level, 'participant')
        subs = unique({datasets(sel).sub}, 'stable');
        % for each participant: indices of its datasets within this acquisition
        groups = cellfun(@(s) sel(strcmp({datasets(sel).sub}, s)), subs, 'UniformOutput', false);
    else
        subs = {''};
        groups = {sel};
    end
    for gg = 1:numel(groups)
        job = base;
        job.datasets = datasets(groups{gg});

        % Sequence type: option > config > inferred from file names
        if ~isempty(opt.seqType)
            job.seqType = char(opt.seqType);
        elseif ~cfgHas('seqType')
            seqs = unique(report.seqType(groups{gg}));
            job.seqType = seqs{1};
        end
        if ~isempty(opt.editTarget)
            job.editTarget = cellstr(opt.editTarget);
        elseif ~cfgHas('editTarget')
            job = osp_jobApplySeqDefaults(job, 'editTarget');
        end
        if ~cfgHas('MM3coModel')
            job = osp_jobApplySeqDefaults(job, 'MM3coModel');
        end
        if strcmp(job.method, 'Osprey_gLCM') && ~cfgHas('ModelProcedure')
            job = osp_jobApplySeqDefaults(job, 'ModelProcedure');
        end

        % Output folder and job name
        name = sprintf('%s_%s', opt.jobName, matlab.lang.makeValidName(uKeys{kk}));
        outDir = output_dir;
        if numel(uKeys) > 1
            outDir = fullfile(outDir, uKeys{kk});
        end
        if ~isempty(subs{gg})
            outDir = fullfile(outDir, ['sub-' subs{gg}]);
            name   = sprintf('%s_sub-%s', name, subs{gg});
        end
        job.jobName      = name;
        job.outputFolder = outDir;

        % Echo times must not be mixed within one job (different basis sets)
        te = report.echoTime(groups{gg});
        te = unique(round(te(~isnan(te)) * 1e4));   % 0.1 ms resolution
        if numel(te) > 1
            fprintf('[OspreyBIDSApp] WARNING (%s): the metabolite scans have different echo times (%s ms).\n', ...
                name, strjoin(compose('%g', te / 10), ', '));
        end

        % Statistics file from participants.tsv (only on request: not BIDS)
        if opt.statFile && isempty(job.file_stat) && ~isempty(report.participants)
            % re-scan only this job's participants/acquisition (exact key match) to write its stat file
            keyRe = ['^' regexptranslate('escape', report.acqKey{sel(1)}) '$'];
            [~, rep2] = osp_bids2job(bids_dir, 'participant_label', {job.datasets.sub}, ...
                'session_label', opt.session_label, 'acq', keyRe, 'rules', opt.rules, ...
                'shortTEWater', opt.shortTEWater, 'statFile', fullfile(outDir, [name '_stat.csv']));
            if ~isempty(rep2.statFile) && numel(job.datasets) > 1
                job.file_stat = rep2.statFile;
            elseif ~isempty(rep2.statFile)
                delete(rep2.statFile);
            end
        end

        issues = osp_jobValidate(job);
        errs = issues(strcmp({issues.severity}, 'error'));
        for ii = 1:numel(issues)
            fprintf('[OspreyBIDSApp] %s (%s): %s\n', upper(issues(ii).severity), name, issues(ii).message);
        end
        jobFile = fullfile(outDir, [name '.json']);
        osp_writeJobJSON(job, jobFile);
        fprintf('[OspreyBIDSApp] Wrote job file %s (%d dataset(s), %s).\n', jobFile, numel(job.datasets), job.seqType);
        jobFiles{end+1} = jobFile; %#ok<AGROW>

        if opt.run
            if ~isempty(errs)
                warning('OspreyBIDSApp:invalidJob', 'Skipping %s: the job has validation errors.', jobFile);
                continue
            end
            MRSCont{end+1} = RunOspreyJob(jobFile); %#ok<AGROW>
        end
    end
end
end

function writeDerivativeDescription(output_dir, bids_dir)
% Write a BIDS derivatives dataset_description.json (if not present)
if ~isfolder(output_dir)
    mkdir(output_dir);
end
descFile = fullfile(output_dir, 'dataset_description.json');
if isfile(descFile)
    return
end
ver = getCurrentVersion;
d.Name        = 'Osprey MRS analysis';
d.BIDSVersion = '1.10.0';
d.DatasetType = 'derivative';
d.GeneratedBy = {struct('Name', 'Osprey', 'Version', ver.Version, ...
                        'CodeURL', 'https://github.com/schorschinho/osprey')};
src = fullfile(bids_dir, 'dataset_description.json');
if isfile(src)
    try
        s = jsondecode(fileread(src));
        if isfield(s, 'Name')
            d.SourceDatasets = {struct('URL', ['file://' strrep(bids_dir, '\', '/')], 'Name', s.Name)};
        end
    catch
    end
end
fid = fopen(descFile, 'w', 'n', 'UTF-8');
fwrite(fid, jsonencode(d, 'PrettyPrint', true), 'char');
fclose(fid);
end
