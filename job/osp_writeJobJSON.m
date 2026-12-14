function [txt, s] = osp_writeJobJSON(job, jobFile)
%% [txt, s] = osp_writeJobJSON(job, jobFile)
%   Converts an Osprey job specification (see osp_jobDefaults) into a JSON
%   job file that can be loaded with OspreyJob.m.
%
%   Values are written with native JSON types (numbers, arrays, objects),
%   and paths are properly escaped. Options that are irrelevant for the
%   chosen configuration (e.g. LCModel settings when fitting with gLCM)
%   are omitted to keep the file readable.
%
%   USAGE:
%       osp_writeJobJSON(job, 'C:\data\derivatives\myJob.json');
%       txt = osp_writeJobJSON(job);      % return the JSON text only
%
%   INPUTS:
%       job      = Osprey job specification struct
%       jobFile  = (optional) output file name. If omitted or empty, no
%                  file is written.
%
%   OUTPUTS:
%       txt      = JSON text
%       s        = struct that was encoded
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

if nargin < 2
    jobFile = '';
end

defaults = osp_jobDefaults;
job      = mergeDefaults(job, defaults);
isEdited = ~strcmp(job.seqType, 'unedited');

s = struct;
%%% 1. Study
s.seqType       = job.seqType;
if isEdited
    s.editTarget = cellstr(job.editTarget);
end
s.dataScenario  = job.dataScenario;
if ~strcmp(job.MultiVoxel, 'SVS')
    s.MultiVoxel = job.MultiVoxel;
end

%%% 2. Processing
s.SpecReg       = job.SpecReg;
if isEdited
    s.SubSpecAlignment = job.SubSpecAlignment;
    s.UnstableWater    = num(job.UnstableWater);
    if ~isempty(job.SubSpecOrder)
        s.SubSpecOrder = job.SubSpecOrder(:)';
    end
end
s.ECCmetab      = num(job.ECCmetab);
s.ECCmm         = num(job.ECCmm);
s.undoPhaseCycle = num(job.undoPhaseCycle);
if strcmp(job.MultiVoxel, 'MRSI')
    s.MoCo = job.MoCo;
end

%%% 3. Fitting
s.method        = job.method;
switch job.method
    case 'Osprey_gLCM'
        mp = struct;
        for fn = {'metab', 'ref', 'w', 'mm'}
            if isfield(job.ModelProcedure, fn{1}) && ~isempty(job.ModelProcedure.(fn{1}))
                mp.(fn{1}) = cellstr(job.ModelProcedure.(fn{1}));
            end
        end
        s.ModelProcedure = mp;
    case 'LCModel'
        if ~isempty(job.controlFile)
            s.controlFile = job.controlFile;
        end
        if ~isempty(job.customLCModelBinary)
            s.customLCModelBinary = job.customLCModelBinary;
        end
end
s.includeMetabs = cellstr(job.includeMetabs);
s.lolim_range   = job.range(1);
s.uplim_range   = job.range(2);
s.lolim_rangew  = job.rangeWater(1);
s.uplim_rangew  = job.rangeWater(2);
s.bLineKnotSpace = job.bLineKnotSpace;
s.fitMM         = num(job.fitMM);
if isEdited
    s.MM3coModel = job.MM3coModel;
    s.FWHMMM3co  = job.FWHMMM3co;
end
if isstruct(job.GAP) && ~isempty(fieldnames(job.GAP))
    s.GAP = job.GAP;
end
if ~isempty(job.basisSet)
    if isfolder(job.basisSet)
        s.basisSet = job.basisSet;
    else
        s.basisSetFile = job.basisSet;
    end
end

%%% 4. Quantification
s.RelaxationAtlas    = num(job.RelaxationAtlas);
s.RelaxationAtlasAge = num(job.RelaxationAtlasAge);

%%% 5. Output
s.saveLCM       = num(job.saveLCM || strcmp(job.method, 'LCModel'));
s.savejMRUI     = num(job.savejMRUI);
s.saveVendor    = num(job.saveVendor);
s.saveNII       = num(job.saveNII);
s.savePDF       = num(job.savePDF);
if ~isempty(job.exportParams)
    s.exportParams = job.exportParams;
end
s.deface        = num(job.deface);
s.cosmetics     = job.cosmetics;

%%% 6. Files
lists = osp_jobFileLists(job);
roles = fieldnames(lists);
for rr = 1:numel(roles)
    s.(roles{rr}) = lists.(roles{rr});
end
if ~isempty(job.file_stat)
    s.file_stat = job.file_stat;
end
s.outputFolder  = job.outputFolder;

%%% Encode
txt = jsonencode(s, 'PrettyPrint', true);

if ~isempty(jobFile)
    [folder, ~, ext] = fileparts(jobFile);
    if isempty(ext)
        jobFile = [jobFile '.json'];
    end
    if ~isempty(folder) && ~isfolder(folder)
        mkdir(folder);
    end
    fid = fopen(jobFile, 'w', 'n', 'UTF-8');
    if fid < 0
        error('osp_writeJobJSON:cannotWrite', 'Could not open %s for writing.', jobFile);
    end
    cleaner = onCleanup(@() fclose(fid));
    fwrite(fid, txt, 'char');
end
end

function v = num(x)
% Ensure numeric (not logical) output so that jsonencode writes 0/1
v = double(x);
end

function job = mergeDefaults(job, defaults)
    % Add default values for any option missing from JOB.
fn = fieldnames(defaults);
for ii = 1:numel(fn)
    if ~isfield(job, fn{ii})
        job.(fn{ii}) = defaults.(fn{ii});
    end
end
end
