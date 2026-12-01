function txt = osp_writeJobM(job, jobFile)
%% txt = osp_writeJobM(job, jobFile)
%   Writes an Osprey job specification (see osp_jobDefaults) as a
%   commented MATLAB job script (.m) that can be loaded with OspreyJob.m.
%   The layout follows the example job files in /exampledata/.
%
%   USAGE:
%       osp_writeJobM(job, 'C:\data\derivatives\myJob.m');
%       txt = osp_writeJobM(job);         % return the script text only
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

if nargin < 2
    jobFile = '';
end
defaults = osp_jobDefaults;
fn = fieldnames(defaults);
for ii = 1:numel(fn)
    if ~isfield(job, fn{ii})
        job.(fn{ii}) = defaults.(fn{ii});
    end
end

isEdited = ~strcmp(job.seqType, 'unedited');
ver      = getCurrentVersion;
L        = {};
    function add(varargin)
        % Append one sprintf-formatted line to the script text.
        L{end+1} = sprintf(varargin{:});
    end

[~, name] = fileparts(jobFile);
if isempty(name), name = job.jobName; end
add('%%%% %s.m', name);
add('%%   Osprey job file created with CreateOspreyJob (Osprey %s) on %s.', ver.Version, char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
add('%%   Load with: MRSCont = OspreyJob(''%s.m'');  or run headless with RunOspreyJob.', name);
add('');
add('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%');
add('%%%%%% 1. SPECIFY SEQUENCE INFORMATION %%%%%%');
add('seqType       = %s;   %% ''unedited'', ''MEGA'', ''HERMES'', ''HERCULES''', q(job.seqType));
add('editTarget    = %s;', cellq(job.editTarget));
add('dataScenario  = %s;   %% ''invivo'', ''phantom'', ''Series''', q(job.dataScenario));
if ~strcmp(job.MultiVoxel, 'SVS')
    add('MultiVoxel    = %s;', q(job.MultiVoxel));
end
add('');
add('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%');
add('%%%%%% 2. SPECIFY DATA HANDLING AND MODELING OPTIONS %%%%%%');
add('opts.SpecReg                  = %s;   %% ''RobSpecReg'', ''ProbSpecReg'', ''RestrSpecReg'', ''none''', q(job.SpecReg));
add('opts.SubSpecAlignment.mets    = %s;   %% ''L2Norm'', ''L1Norm'', ''none'' (edited data only)', q(job.SubSpecAlignment.mets));
add('opts.SubSpecAlignment.mm      = %s;', q(job.SubSpecAlignment.mm));
add('opts.UnstableWater            = %s;', mat2str(double(job.UnstableWater)));
if ~isempty(job.SubSpecOrder)
    add('opts.Order                    = %s;', mat2str(job.SubSpecOrder));
end
add('opts.ECC.raw                  = %s;   %% eddy-current correction (scalar or one value per dataset)', mat2str(double(job.ECCmetab)));
add('opts.ECC.mm                   = %s;', mat2str(double(job.ECCmm)));
add('opts.load.undoPhaseCycle      = %s;   %% NIfTI-MRS only', mat2str(double(job.undoPhaseCycle)));
if strcmp(job.MultiVoxel, 'MRSI')
    add('opts.MoCo.target              = %s;   %% ''none'', ''full'', ''fullNoPhase''', q(job.MoCo.target));
    add('opts.MoCo.thresh.thresh       = %s;', num2str(job.MoCo.thresh.thresh));
    add('opts.MoCo.thresh.ph_thresh    = %s;', num2str(job.MoCo.thresh.ph_thresh));
    add('opts.MoCo.thresh.last_resort_thresh = %s;', num2str(job.MoCo.thresh.last_resort_thresh));
end
add('');
add('%% Export options');
add('opts.saveLCM                  = %d;', double(job.saveLCM || strcmp(job.method, 'LCModel')));
add('opts.savejMRUI                = %d;', double(job.savejMRUI));
add('opts.saveVendor               = %d;', double(job.saveVendor));
add('opts.saveNII                  = %d;', double(job.saveNII));
add('opts.savePDF                  = %d;', double(job.savePDF));
add('opts.exportParams.flag        = %d;', double(~isempty(job.exportParams)));
add('opts.exportParams.path        = %s;', q(job.exportParams));
add('opts.img.deface               = %d;', double(job.deface));
add('opts.cosmetics.LB             = %s;', num2str(job.cosmetics.LB));
add('opts.cosmetics.Zoom           = %s;', num2str(job.cosmetics.Zoom));
add('');
add('%% Fitting');
add('opts.fit.method               = %s;   %% ''Osprey_gLCM'', ''LCModel''', q(job.method));
add('opts.fit.includeMetabs        = %s;', cellq(job.includeMetabs));
add('opts.fit.range                = %s;', mat2str(job.range));
add('opts.fit.rangeWater           = %s;', mat2str(job.rangeWater));
add('opts.fit.bLineKnotSpace       = %s;', num2str(job.bLineKnotSpace));
add('opts.fit.fitMM                = %d;', double(job.fitMM));
if isEdited
    add('opts.fit.coMM3                = %s;', q(job.MM3coModel));
    add('opts.fit.FWHMcoMM3            = %s;', num2str(job.FWHMMM3co));
end
if isstruct(job.GAP)
    gf = fieldnames(job.GAP);
    for ii = 1:numel(gf)
        add('opts.fit.GAP.%s = %s;', gf{ii}, mat2str(job.GAP.(gf{ii})));
    end
end
if ~isempty(job.basisSet)
    if isfolder(job.basisSet)
        add('opts.fit.basissetFolder       = %s;', q(job.basisSet));
    else
        add('opts.fit.basisSetFile         = %s;', q(job.basisSet));
    end
end
if strcmp(job.method, 'Osprey_gLCM')
    for fn2 = {'metab', 'ref', 'w', 'mm'}
        if isfield(job.ModelProcedure, fn2{1}) && ~isempty(job.ModelProcedure.(fn2{1}))
            add('opts.fit.ModelProcedure.%-5s = %s;', fn2{1}, cellq(job.ModelProcedure.(fn2{1}), true));
        end
    end
elseif strcmp(job.method, 'LCModel')
    if ~isempty(job.controlFile)
        add('opts.fit.controlFile          = %s;', q(job.controlFile));
    end
    if ~isempty(job.customLCModelBinary)
        add('opts.fit.customLCModelBinary  = %s;', q(job.customLCModelBinary));
    end
end
add('');
add('%% Quantification');
add('opts.quantify.RelaxationAtlas    = %d;', double(job.RelaxationAtlas));
add('opts.quantify.RelaxationAtlasAge = %d;', double(job.RelaxationAtlasAge));
add('');
add('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%');
add('%%%%%% 3. SPECIFY MRS DATA AND STRUCTURAL IMAGING FILES %%%%%%');
add('%% One entry per dataset. All non-empty lists must have the same length.');
add('clear files files_ref files_w files_mm files_mm_ref files_nii files_seg files_sense');
lists = osp_jobFileLists(job);
keys  = fieldnames(lists);
for kk = 1:numel(keys)
    vals = lists.(keys{kk});
    if strcmp(keys{kk}, 'files_seg')
        % one nested cell literal per dataset ({GM, WM, CSF} or {4D})
        items = cellfun(@(c) cellq(c, true), vals, 'UniformOutput', false);
    else
        % one quoted path per dataset
        items = cellfun(@q, vals, 'UniformOutput', false);
    end
    add('%s = { ...', keys{kk});
    for ii = 1:numel(items)
        lbl = '';
        if ii <= numel(job.datasets) && ~isempty(job.datasets(ii).label)
            lbl = ['   % ' job.datasets(ii).label];
        end
        add('    %s, ...%s', items{ii}, lbl);
    end
    add('    };');
end
add('');
add('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%');
add('%%%%%% 4. SPECIFY STAT FILE %%%%%%');
add('file_stat     = %s;', q(job.file_stat));
add('');
add('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%');
add('%%%%%% 5. SPECIFY OUTPUT FOLDER %%%%%%');
add('outputFolder  = %s;', q(job.outputFolder));

txt = strjoin(L, newline);
txt = [txt newline];

if ~isempty(jobFile)
    [folder, ~, ext] = fileparts(jobFile);
    if isempty(ext)
        jobFile = [jobFile '.m'];
    end
    if ~isempty(folder) && ~isfolder(folder)
        mkdir(folder);
    end
    fid = fopen(jobFile, 'w', 'n', 'UTF-8');
    if fid < 0
        error('osp_writeJobM:cannotWrite', 'Could not open %s for writing.', jobFile);
    end
    cleaner = onCleanup(@() fclose(fid));
    fwrite(fid, txt, 'char');
end
end

function s = q(str)
% Quote a char array as a MATLAB string literal
str = char(str);
s = ['''' strrep(str, '''', '''''') ''''];
end

function s = cellq(c, multiline)
% Format a cellstr as a MATLAB cell literal
if nargin < 2, multiline = false; end
c = cellstr(c);
items = cellfun(@q, c, 'UniformOutput', false);
if multiline && numel(items) > 1
    s = ['{' strjoin(items, [', ...' newline '        ']) '}'];
else
    s = ['{' strjoin(items, ', ') '}'];
end
end
