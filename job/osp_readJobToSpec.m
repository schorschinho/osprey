function job = osp_readJobToSpec(jobFile, base)
%% job = osp_readJobToSpec(jobFile, base)
%   Reads an existing Osprey job file (.json or .m) into an Osprey job
%   specification (see osp_jobDefaults), e.g. to edit it in the
%   CreateOspreyJob app. Unlike OspreyJob.m, this function has no side
%   effects (no output folder or container is created).
%
%   INPUTS:
%       jobFile = .json or .m job file
%       base    = (optional) job specification to start from. Use this to
%                 apply a partial JSON configuration (e.g. only fitting
%                 options) on top of existing settings; options missing
%                 from the file keep their value from base.
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

[~, name, ext] = fileparts(jobFile);
isPartial = nargin >= 2 && ~isempty(base);
if isPartial
    job = base;
else
    job = osp_jobDefaults;
    job.jobName = name;
end

switch lower(ext)
    case '.json'
        s = osp_readJobJSON(jobFile);
        if isPartial && ~isfield(s, 'method')
            s.method = job.method;
        end
        keepDatasets = job.datasets;
        job = fromJSON(job, s);
        if isPartial && ~isfield(s, 'files')
            job.datasets = keepDatasets;
        end
    case '.m'
        v = runJobScript(jobFile);
        job = fromScript(job, v);
    otherwise
        error('osp_readJobToSpec:format', 'Only .json and .m job files can be imported (got %s).', ext);
end
end

%% ------------------------------------------------------------------------
function job = fromJSON(job, s)
    % Copy the keys of a decoded JSON job S into the job specification.
str = @(k) isfield(s, k) && ~isempty(s.(k));
if str('seqType'),      job.seqType = s.seqType; end
if str('editTarget'),   job.editTarget = row(cellstr(s.editTarget)); end
if str('dataScenario'), job.dataScenario = s.dataScenario; end
if str('MultiVoxel'),   job.MultiVoxel = s.MultiVoxel; end
if str('SpecReg'),      job.SpecReg = s.SpecReg; end
if str('SubSpecAlignment')
    if isstruct(s.SubSpecAlignment)
        job.SubSpecAlignment = mergeStruct(job.SubSpecAlignment, s.SubSpecAlignment);
    else
        job.SubSpecAlignment.mets = s.SubSpecAlignment;
    end
end
numKeys = {'UnstableWater','UnstableWater'; 'SubSpecOrder','SubSpecOrder'; 'ECCmetab','ECCmetab'; ...
           'ECCmm','ECCmm'; 'undoPhaseCycle','undoPhaseCycle'; 'bLineKnotSpace','bLineKnotSpace'; ...
           'fitMM','fitMM'; 'FWHMMM3co','FWHMMM3co'; 'RelaxationAtlas','RelaxationAtlas'; ...
           'RelaxationAtlasAge','RelaxationAtlasAge'; 'saveLCM','saveLCM'; 'savejMRUI','savejMRUI'; ...
           'saveJMRUI','savejMRUI'; 'saveVendor','saveVendor'; 'saveNII','saveNII'; 'savePDF','savePDF'; ...
           'deface','deface'};
for kk = 1:size(numKeys, 1)
    if isfield(s, numKeys{kk, 1})
        v = toNum(s.(numKeys{kk, 1}));
        if ~isempty(v) || strcmp(numKeys{kk, 2}, 'SubSpecOrder')
            job.(numKeys{kk, 2}) = row(v);
        end
    end
end
if str('MoCo') && isstruct(s.MoCo), job.MoCo = mergeStruct(job.MoCo, s.MoCo); end
if str('method'),       job.method = s.method; else, job.method = 'Osprey_gLCM'; end
if str('ModelProcedure')
    mp = struct('metab', {{}}, 'ref', {{}}, 'w', {{}}, 'mm', {{}});
    for f = fieldnames(mp)'
        if isfield(s.ModelProcedure, f{1})
            mp.(f{1}) = row(cellstr(s.ModelProcedure.(f{1})));
        end
    end
    job.ModelProcedure = mp;
end
if str('includeMetabs'), job.includeMetabs = row(cellstr(s.includeMetabs)); end
if isfield(s, 'range'),        job.range = row(toNum(s.range)); end
if isfield(s, 'lolim_range'),  job.range(1) = toNum(s.lolim_range); end
if isfield(s, 'uplim_range'),  job.range(2) = toNum(s.uplim_range); end
if isfield(s, 'rangeWater'),   job.rangeWater = row(toNum(s.rangeWater)); end
if isfield(s, 'lolim_rangew'), job.rangeWater(1) = toNum(s.lolim_rangew); end
if isfield(s, 'uplim_rangew'), job.rangeWater(2) = toNum(s.uplim_rangew); end
if str('MM3coModel'),   job.MM3coModel = s.MM3coModel; end
if str('GAP') && isstruct(s.GAP)
    g = fieldnames(s.GAP);
    for ii = 1:numel(g), job.GAP.(g{ii}) = row(toNum(s.GAP.(g{ii}))); end
end
if str('basisSet'),     job.basisSet = s.basisSet; end
if str('basisSetFile'), job.basisSet = s.basisSetFile; end
if str('controlFile'),  job.controlFile = s.controlFile; end
if str('customLCModelBinary'), job.customLCModelBinary = s.customLCModelBinary; end
if str('file_stat'),    job.file_stat = first(s.file_stat); end
if str('outputFolder'), job.outputFolder = first(s.outputFolder); end
if str('exportParams'), job.exportParams = first(s.exportParams); end
if str('cosmetics') && isstruct(s.cosmetics), job.cosmetics = mergeStruct(job.cosmetics, s.cosmetics); end

lists = struct;
[~, catalog] = osp_jobDefaults;
for rr = 1:size(catalog.roles, 1)
    key = catalog.roles{rr, 2};
    if isfield(s, key)
        lists.(key) = s.(key);
    elseif strcmp(key, 'files_sense') && isfield(s, 'sense')
        lists.(key) = s.sense;
    end
end
job.datasets = listsToDatasets(lists, catalog);
end

%% ------------------------------------------------------------------------
function job = fromScript(job, v)
    % Copy the variables of an .m job script (seqType, opts.*, files*, ...)
    % into the job specification.
if isfield(v, 'seqType'),      job.seqType = v.seqType; end
if isfield(v, 'editTarget'),   job.editTarget = row(cellstr(v.editTarget)); end
if isfield(v, 'dataScenario'), job.dataScenario = v.dataScenario; end
if isfield(v, 'MultiVoxel'),   job.MultiVoxel = v.MultiVoxel; end
if isfield(v, 'file_stat'),    job.file_stat = char(v.file_stat); end
if isfield(v, 'outputFolder'), job.outputFolder = char(v.outputFolder); end
if isfield(v, 'opts')
    o = v.opts;
    job = copyIf(job, 'SpecReg', o, {'SpecReg'});
    if isfield(o, 'SubSpecAlignment')
        if isstruct(o.SubSpecAlignment)
            job.SubSpecAlignment = mergeStruct(job.SubSpecAlignment, o.SubSpecAlignment);
        else
            job.SubSpecAlignment.mets = o.SubSpecAlignment;
        end
    end
    job = copyIf(job, 'UnstableWater', o, {'UnstableWater'});
    job = copyIf(job, 'SubSpecOrder', o, {'Order'});
    job = copyIf(job, 'ECCmetab', o, {'ECC', 'raw'});
    job = copyIf(job, 'ECCmm', o, {'ECC', 'mm'});
    job = copyIf(job, 'undoPhaseCycle', o, {'load', 'undoPhaseCycle'});
    job = copyIf(job, 'saveLCM', o, {'saveLCM'});
    job = copyIf(job, 'savejMRUI', o, {'saveJMRUI'});
    job = copyIf(job, 'savejMRUI', o, {'savejMRUI'});
    job = copyIf(job, 'saveVendor', o, {'saveVendor'});
    job = copyIf(job, 'saveNII', o, {'saveNII'});
    job = copyIf(job, 'savePDF', o, {'savePDF'});
    job = copyIf(job, 'deface', o, {'img', 'deface'});
    if isfield(o, 'exportParams') && isfield(o.exportParams, 'flag') && o.exportParams.flag
        job.exportParams = char(o.exportParams.path);
    end
    if isfield(o, 'cosmetics'), job.cosmetics = mergeStruct(job.cosmetics, o.cosmetics); end
    if isfield(o, 'MoCo'),      job.MoCo = mergeStruct(job.MoCo, o.MoCo); end
    if isfield(o, 'quantify')
        job = copyIf(job, 'RelaxationAtlas', o, {'quantify', 'RelaxationAtlas'});
        job = copyIf(job, 'RelaxationAtlasAge', o, {'quantify', 'RelaxationAtlasAge'});
    end
    if isfield(o, 'fit')
        job = copyIf(job, 'method', o, {'fit', 'method'});
        job = copyIf(job, 'includeMetabs', o, {'fit', 'includeMetabs'});
        job = copyIf(job, 'range', o, {'fit', 'range'});
        job = copyIf(job, 'rangeWater', o, {'fit', 'rangeWater'});
        job = copyIf(job, 'bLineKnotSpace', o, {'fit', 'bLineKnotSpace'});
        job = copyIf(job, 'fitMM', o, {'fit', 'fitMM'});
        job = copyIf(job, 'MM3coModel', o, {'fit', 'coMM3'});
        job = copyIf(job, 'FWHMMM3co', o, {'fit', 'FWHMcoMM3'});
        job = copyIf(job, 'basisSet', o, {'fit', 'basissetFolder'});
        job = copyIf(job, 'basisSet', o, {'fit', 'basisSetFile'});
        job = copyIf(job, 'controlFile', o, {'fit', 'controlFile'});
        job = copyIf(job, 'customLCModelBinary', o, {'fit', 'customLCModelBinary'});
        if isfield(o.fit, 'GAP') && isstruct(o.fit.GAP)
            g = fieldnames(o.fit.GAP);
            job.GAP = struct();
            for ii = 1:numel(g)
                if ~isempty(o.fit.GAP.(g{ii})), job.GAP.(g{ii}) = o.fit.GAP.(g{ii}); end
            end
        end
        if isfield(o.fit, 'ModelProcedure')
            mp = struct('metab', {{}}, 'ref', {{}}, 'w', {{}}, 'mm', {{}});
            for f = fieldnames(mp)'
                if isfield(o.fit.ModelProcedure, f{1})
                    mp.(f{1}) = row(cellstr(o.fit.ModelProcedure.(f{1})));
                end
            end
            job.ModelProcedure = mp;
        end
    end
    if ~isfield(o, 'fit') || ~isfield(o.fit, 'method')
        job.method = 'Osprey_gLCM';
    end
end
[~, catalog] = osp_jobDefaults;
lists = struct;
for rr = 1:size(catalog.roles, 1)
    key = catalog.roles{rr, 2};
    if isfield(v, key), lists.(key) = v.(key); end
end
job.datasets = listsToDatasets(lists, catalog);
end

%% ------------------------------------------------------------------------
function ds = listsToDatasets(lists, catalog)
    % Turn per-role file lists (files, files_ref, ...) into dataset entries
    % and label them from BIDS entities in the metabolite path.
ds = osp_jobNewDataset();
ds(1) = [];
if ~isfield(lists, 'files') || isempty(lists.files)
    return
end
files = lists.files;
if ischar(files), files = {files}; end
nDs = numel(files);
for kk = 1:nDs
    ds(kk) = osp_jobNewDataset();
end
for rr = 1:size(catalog.roles, 1)
    role = catalog.roles{rr, 1};
    key  = catalog.roles{rr, 2};
    if ~isfield(lists, key) || isempty(lists.(key)), continue, end
    vals = lists.(key);
    if ischar(vals), vals = {vals}; end
    for kk = 1:min(nDs, numel(vals))
        val = vals{kk};
        if strcmp(role, 'seg')
            ds(kk).seg = row(cellstr(val));
        else
            if iscell(val), val = val{1}; end
            ds(kk).(role) = strtrim(char(val));
        end
    end
end
for kk = 1:nDs
    [ds(kk).sub, ds(kk).ses] = guessBIDS(ds(kk).metab);
    if ~isempty(ds(kk).sub)
        % label 'sub-XX', plus '_ses-YY' if a session is present
        ds(kk).label = strjoin([{['sub-' ds(kk).sub]}, repmat({['ses-' ds(kk).ses]}, 1, ~isempty(ds(kk).ses))], '_');
    else
        ds(kk).label = sprintf('Dataset %d', kk);
    end
end
end

function [sub, ses] = guessBIDS(p)
    % Subject and session labels from sub-XX/ses-YY entities in a path.
sub = ''; ses = '';
t = regexp(p, 'sub-([a-zA-Z0-9]+)', 'tokens', 'once');
if ~isempty(t), sub = t{1}; end
t = regexp(p, 'ses-([a-zA-Z0-9]+)', 'tokens', 'once');
if ~isempty(t), ses = t{1}; end
end

function job = copyIf(job, target, s, path)
    % Copy the nested field PATH of S to JOB.(TARGET) if it exists and is
    % non-empty (SubSpecOrder may be empty).
for ii = 1:numel(path)
    if ~isstruct(s) || ~isfield(s, path{ii})
        return
    end
    s = s.(path{ii});
end
if isempty(s) && ~strcmp(target, 'SubSpecOrder')
    return
end
if iscell(s) && strcmp(target, 'includeMetabs')
    s = row(s);
end
job.(target) = s;
end

function a = mergeStruct(a, b)
    % Overwrite the fields of A with the fields of B.
f = fieldnames(b);
for ii = 1:numel(f)
    a.(f{ii}) = b.(f{ii});
end
end

function v = toNum(v)
    % Convert string values from older job files ("1", "[0 1]") to numbers.
if ischar(v) || isstring(v)
    v = str2num(char(v)); %#ok<ST2NM>
elseif islogical(v)
    v = double(v);
end
end

function v = row(v)
    % Reshape vectors to row vectors.
if isvector(v) || isempty(v)
    v = reshape(v, 1, []);
end
end

function v = first(v)
    % First element of a string or cell array of strings, as char.
if iscell(v)
    if isempty(v), v = ''; else, v = v{1}; end
end
v = char(v);
end

%% ------------------------------------------------------------------------
function vars = runJobScript(jobFile__)
% Run an .m job script in an isolated workspace and collect its variables
run(jobFile__);
clear jobFile__
names__ = who;
vars = struct;
for ii__ = 1:numel(names__)
    if ~strcmp(names__{ii__}, 'ii__') && ~strcmp(names__{ii__}, 'names__') && ~strcmp(names__{ii__}, 'vars')
        vars.(names__{ii__}) = eval(names__{ii__});
    end
end
end
