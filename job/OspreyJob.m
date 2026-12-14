function [MRSCont] = OspreyJob(jobFile,GUI,debug)
%% [MRSCont] = OspreyJob(jobFile)
%   This function loads the Osprey job defined in jobFile.
%   The job can be submitted in the following formats:
%       - .m    (MATLAB script, see /exampledata/ for commented examples)
%       - .json (e.g. created with the CreateOspreyJob app, osp_writeJobJSON
%                or OspreyBIDSApp)
%
%   A valid Osprey job contains four distinct classes of items:
%       1. basic information on the MRS sequence used
%       2. several settings for data handling and modeling
%       3. a list of MRS (and, optionally, structural imaging) data files
%          to be loaded
%       4. an output folder to store the results and exported files
%
%   See the example files in the /exampledata/ folder for details.
%
%   USAGE:
%       [MRSCont] = OspreyJob(jobFile);
%
%   INPUTS:
%       jobFile     = File containing a correct Osprey job definition.
%                     Accepted file formats are .m and .json.
%       GUI         = flag to decide whether plot is used in GUI
%
%   OUTPUTS:
%       MRSCont     = Osprey MRS data container.
%
%   AUTHOR:
%       Dr. Georg Oeltzschner (Johns Hopkins University, 2019-07-15)
%       goeltzs1@jhmi.edu
%
%   HISTORY:
%       2019-07-15: First version of the code.


% Close any remaining open figures and parse input arguments
close all;
warning('off','all');
if nargin < 3
    debug = '00';
    if nargin<2
        GUI = 0;
    end
end

%%% 1. INITIALISE DATA CONTAINER WITH DEFAULT SETTINGS
[MRSCont] = OspreySettings;
VersionStruct  = getCurrentVersion;

%%% 2. CHECK JOB INPUT FILE FORMAT %%%
[~,~,ext] = fileparts(jobFile);
switch ext
    case '.m'
        jobFileFormat = 'm';
    case '.json'
        jobFileFormat = 'json';
    case '.csv'
        error('OspreyJob:csvNotSupported', ['CSV job files are no longer supported (Osprey 3.0). ' ...
            'Please use a .json or .m job file - the CreateOspreyJob app can create one for you.']);
    otherwise
        error('OspreyJob:unknownFormat', 'Unrecognized job file datatype. Job files need to end in .m or .json.');
end


%%% 3a. LOAD AND RUN M FILE %%%
if strcmp(jobFileFormat, 'm')
    run(jobFile);
end

%%% 3c. LOAD JSON FILE %%%
% JSON job files can be written by the CreateOspreyJob app, by
% osp_writeJobJSON / OspreyBIDSApp, or by hand. Values may be stored with
% native JSON types (numbers, arrays, objects) or - as in job files
% created by earlier Osprey versions - as strings ("1", "0.5").
if strcmp(jobFileFormat,'json')
    jobStruct  = osp_readJobJSON(jobFile);

    % Check whether the relevant fieldnames have been entered,
    % and save them as separate cells to be saved into the MRSCont
    % container.
    if isfield(jobStruct, 'files')
        files = localFileList(jobStruct.files);
    else
        error('Invalid job file! A job file needs to contain at least metabolite data in the field ''files''.');
    end
    if isfield(jobStruct, 'files_mm')  %re_mm Adding functionality for MM
        files_mm = localFileList(jobStruct.files_mm);   %re_mm
    end %re_mm
    if isfield(jobStruct, 'files_mm_ref')
        files_mm_ref = localFileList(jobStruct.files_mm_ref);
    end
    if isfield(jobStruct, 'files_ref')
        files_ref = localFileList(jobStruct.files_ref);
    end
    if isfield(jobStruct, 'files_w')
        files_w = localFileList(jobStruct.files_w);
    end
    if isfield(jobStruct, 'files_nii')
        files_nii = localFileList(jobStruct.files_nii);
    end
    if isfield(jobStruct, 'files_seg')
        files_seg = localSegList(jobStruct.files_seg);
    end
    if isfield(jobStruct, 'files_sense')
        files_sense = localFileList(jobStruct.files_sense);
    elseif isfield(jobStruct, 'sense')
        files_sense = localFileList(jobStruct.sense);
    end
    if isfield(jobStruct, 'outputFolder')
        outputFolder = localFirst(jobStruct.outputFolder);
    else
        error('Invalid job file! A job file needs to specify an output folder.');
    end
    if isfield(jobStruct, 'file_stat')
        file_stat = localFirst(jobStruct.file_stat);
    end
    if isfield(jobStruct,'seqType')
        seqType = jobStruct.seqType;
    else
        seqType = 'unedited';
    end
    if isfield(jobStruct,'MultiVoxel')
        MultiVoxel = jobStruct.MultiVoxel;
    end
    if isfield(jobStruct,'editTarget')
        % If absent, the sequence-specific default is used (see below)
        editTarget = reshape(cellstr(jobStruct.editTarget), 1, []);
    end
    if isfield(jobStruct,'dataScenario')
        dataScenario = jobStruct.dataScenario;
    else
        dataScenario = 'invivo';
    end
    if isfield(jobStruct,'SpecReg')
        MRSCont.opts.SpecReg = jobStruct.SpecReg;
    else
        MRSCont.opts.SpecReg = 'RobSpecReg';
    end
    if isfield(jobStruct,'SubSpecAlignment')
        % Either a string (metabolite data) or an object with fields
        % "mets" and "mm"
        MRSCont.opts.SubSpecAlignment = jobStruct.SubSpecAlignment;
    else
        MRSCont.opts.SubSpecAlignment = 'L2Norm';
    end
    if isfield(jobStruct,'UnstableWater')
        MRSCont.opts.UnstableWater = localNum(jobStruct.UnstableWater);
    else
        MRSCont.opts.UnstableWater = 0;
    end
    if isfield(jobStruct,'ECCmetab')
        MRSCont.opts.ECC.raw = localNum(jobStruct.ECCmetab)';
    end
    if isfield(jobStruct,'ECCmm')
        MRSCont.opts.ECC.mm = localNum(jobStruct.ECCmm)';
    else
        MRSCont.opts.ECC.mm = 1;
    end
    if isfield(jobStruct,'MM3coModel')
        opts.fit.coMM3 = jobStruct.MM3coModel;
    end
    if isfield(jobStruct,'FWHMMM3co')
        opts.fit.FWHMcoMM3 = localNum(jobStruct.FWHMMM3co);
    end
    if exist('opts','var') && isfield(opts,'fit') && isfield(opts.fit,'coMM3') && ...
            (~isfield(opts.fit,'FWHMcoMM3') || isempty(opts.fit.FWHMcoMM3))
        opts.fit.FWHMcoMM3 = 14;
    end
    if isfield(jobStruct,'saveLCM')
        MRSCont.opts.saveLCM = localNum(jobStruct.saveLCM);
    else
        MRSCont.opts.saveLCM = 0;
    end
    if isfield(jobStruct,'savejMRUI')
        MRSCont.opts.savejMRUI = localNum(jobStruct.savejMRUI);
    elseif isfield(jobStruct,'saveJMRUI')
        MRSCont.opts.savejMRUI = localNum(jobStruct.saveJMRUI);
    else
        MRSCont.opts.savejMRUI = 0;
    end
    if isfield(jobStruct,'saveVendor')
        MRSCont.opts.saveVendor = localNum(jobStruct.saveVendor);
    else
        MRSCont.opts.saveVendor = 0;
    end
    if isfield(jobStruct,'saveNII')
        MRSCont.opts.saveNII = localNum(jobStruct.saveNII);
    else
        MRSCont.opts.saveNII = 0;
    end
    if isfield(jobStruct,'savePDF')
        MRSCont.opts.savePDF = localNum(jobStruct.savePDF);
    else
        MRSCont.opts.savePDF = 0;
    end
    if isfield(jobStruct,'includeMetabs')
        opts.fit.includeMetabs = reshape(cellstr(jobStruct.includeMetabs), 1, []);
    else
        opts.fit.includeMetabs = {'default'};
    end
    if isfield(jobStruct,'method')
        opts.fit.method = jobStruct.method;
    else
        opts.fit.method = 'Osprey_gLCM';
    end
    if isfield(jobStruct,'range')
        opts.fit.range = reshape(localNum(jobStruct.range), 1, []);
    elseif isfield(jobStruct,'lolim_range') && isfield(jobStruct,'uplim_range')
        opts.fit.range = [localNum(jobStruct.lolim_range) localNum(jobStruct.uplim_range)];
    else
        MRSCont.opts.fit.range = [0.2 4.2] ;
    end
    if isfield(jobStruct,'rangeWater')
        MRSCont.opts.fit.rangeWater = reshape(localNum(jobStruct.rangeWater), 1, []);
    elseif isfield(jobStruct,'lolim_rangew') && isfield(jobStruct,'uplim_rangew')
        MRSCont.opts.fit.rangeWater = [localNum(jobStruct.lolim_rangew) localNum(jobStruct.uplim_rangew)];
    else
        MRSCont.opts.fit.rangeWater = [2.0 7.4] ;
    end
    if isfield(jobStruct,'bLineKnotSpace')
        MRSCont.opts.fit.bLineKnotSpace = localNum(jobStruct.bLineKnotSpace);
    else
        MRSCont.opts.fit.bLineKnotSpace = 0.4;
    end
    if isfield(jobStruct,'fitMM')
        MRSCont.opts.fit.fitMM = localNum(jobStruct.fitMM);
    else
        MRSCont.opts.fit.fitMM = 1;
    end
    if isfield(jobStruct,'GAP') && isstruct(jobStruct.GAP)
        gapNames = fieldnames(jobStruct.GAP);
        for gg = 1:length(gapNames)
            opts.fit.GAP.(gapNames{gg}) = reshape(localNum(jobStruct.GAP.(gapNames{gg})), 1, []);
        end
    end
    if isfield(jobStruct,'RelaxationAtlas')
        MRSCont.opts.quantify.RelaxationAtlas = localNum(jobStruct.RelaxationAtlas);
    else
        MRSCont.opts.quantify.RelaxationAtlas = 0;
    end
    if isfield(jobStruct,'RelaxationAtlasAge')
        MRSCont.opts.quantify.RelaxationAtlasAge = localNum(jobStruct.RelaxationAtlasAge);
    else
        MRSCont.opts.quantify.RelaxationAtlasAge = 0;
    end
    if isfield(jobStruct,'basisSet') && ~isempty(jobStruct.basisSet)
        if isfolder(jobStruct.basisSet)
            opts.fit.basissetFolder = jobStruct.basisSet;
        else
            opts.fit.basisSetFile = jobStruct.basisSet;
        end
    end
    if isfield(jobStruct,'basisSetFile') && ~isempty(jobStruct.basisSetFile)
        opts.fit.basisSetFile = jobStruct.basisSetFile;
    end
    if isfield(jobStruct,'controlFile') && ~isempty(jobStruct.controlFile)
        MRSCont.opts.fit.controlFile = jobStruct.controlFile;
    end
    if isfield(jobStruct,'customLCModelBinary') && ~isempty(jobStruct.customLCModelBinary)
        MRSCont.opts.fit.customLCModelBinary = jobStruct.customLCModelBinary;
    end
    if isfield(jobStruct,'deface')
        opts.img.deface = localNum(jobStruct.deface);
    else
        opts.img.deface = 0;
    end
    if isfield(jobStruct,'undoPhaseCycle')
        opts.load.undoPhaseCycle = localNum(jobStruct.undoPhaseCycle);
    else
        opts.load.undoPhaseCycle = 1;
    end
    if isfield(jobStruct,'SubSpecOrder')
        MRSCont.opts.Order = reshape(localNum(jobStruct.SubSpecOrder), 1, []);
    else
        MRSCont.opts.Order = [];
    end
    if isfield(jobStruct,'cosmetics') && isstruct(jobStruct.cosmetics)
        cosNames = fieldnames(jobStruct.cosmetics);
        for cc = 1:length(cosNames)
            MRSCont.opts.cosmetics.(cosNames{cc}) = localNum(jobStruct.cosmetics.(cosNames{cc}));
        end
    end
    if isfield(jobStruct,'MoCo') && isstruct(jobStruct.MoCo)
        MRSCont.opts.MoCo = jobStruct.MoCo;
    end
    debug = '11';
    if isfield(jobStruct,'exportParams') && ~isempty(jobStruct.exportParams)
        MRSCont.opts.exportParams.flag = 1;
        MRSCont.opts.exportParams.path = jobStruct.exportParams;
        assert(ischar(jobStruct.exportParams) || isstring(jobStruct.exportParams), 'When exporting spectral fitting parameters, "exportParams" must be a string specifying the save directory')
    else
        fprintf('Spectral fitting parameters will not be saved (default). Please indicate otherwise in the job file \n');
        MRSCont.opts.exportParams.flag = 0;
        MRSCont.opts.exportParams.path = {};
    end
    if isfield(jobStruct,'ModelProcedure')
        mpNames = {'metab','ref','w','mm'};
        for mm = 1:length(mpNames)
            if isfield(jobStruct.ModelProcedure, mpNames{mm})
                mpEntry = jobStruct.ModelProcedure.(mpNames{mm});
                if ischar(mpEntry) || isstring(mpEntry)
                    mpEntry = cellstr(mpEntry);
                end
                % One row of model procedures per spectrum to be modeled
                if isvector(mpEntry)
                    mpEntry = reshape(mpEntry, 1, []);
                end
                opts.fit.ModelProcedure.(mpNames{mm}) = mpEntry;
            end
        end
    end
end

if exist('opts','var')
    names = fields(opts);
    for f = 1 : length(names)
        if ~strcmp(names{f},'fit') && ~strcmp(names{f},'ECC')
            MRSCont.opts.(names{f}) = opts.(names{f});
        else
            names_second = fields(opts.(names{f}));
            for nf = 1 : length(names_second)
                MRSCont.opts.(names{f}).(names_second{nf}) = opts.(names{f}).(names_second{nf}); 
            end
        end
    end
end

% Several example job files use 'opts.saveJMRUI'; the option is called
% 'savejMRUI' internally.
if isfield(MRSCont.opts, 'saveJMRUI')
    MRSCont.opts.savejMRUI = MRSCont.opts.saveJMRUI;
    MRSCont.opts = rmfield(MRSCont.opts, 'saveJMRUI');
end

if ~isfield(MRSCont.opts.fit, 'method') || isempty(MRSCont.opts.fit.method)
    MRSCont.opts.fit.method = 'Osprey_gLCM';
end

% The legacy Osprey linear-combination model is no longer supported as a
% fitting method in job files (Osprey 3.0 and later).
switch MRSCont.opts.fit.method
    case {'Osprey_gLCM', 'LCModel'}
        % supported
    case 'Osprey'
        error('OspreyJob:legacyFitMethod', ['The legacy fitting method ''Osprey'' is no longer supported (Osprey 3.0). ' ...
            'Please set the fitting method in your job file to ''Osprey_gLCM'' (recommended) or ''LCModel'':\n' ...
            '   .m job file:    opts.fit.method = ''Osprey_gLCM'';\n' ...
            '   .json job file: "method": "Osprey_gLCM"\n' ...
            'If no model procedures are specified, the defaults for your sequence type are used.']);
    otherwise
        error('OspreyJob:unknownFitMethod', 'Unknown fitting method ''%s''. Valid options are ''Osprey_gLCM'' and ''LCModel''.', ...
            MRSCont.opts.fit.method);
end

if ~isfield(MRSCont.opts, 'UnstableWater')
    MRSCont.opts.UnstableWater = 0;
end

if ~isfield(MRSCont.opts, 'Order')
    MRSCont.opts.Order = [];
end

if ~isfield(MRSCont.opts, 'SubSpecAlignment')
    MRSCont.opts.SubSpecAlignment.mets = 'L2Norm';
    MRSCont.opts.SubSpecAlignment.mm = 'none';
else if ~isfield(MRSCont.opts.SubSpecAlignment, 'mets')
    SubSpecAlignment = MRSCont.opts.SubSpecAlignment;
    MRSCont.opts = rmfield(MRSCont.opts,'SubSpecAlignment');
    MRSCont.opts.SubSpecAlignment.mets = SubSpecAlignment;
    MRSCont.opts.SubSpecAlignment.mm = 'none'; 
    end
end

if ~isfield(MRSCont.opts,'exportParams')
    fprintf('Spectral fitting parameters will not be saved (default). Please indicate otherwise in the job file \n');
    MRSCont.opts.exportParams.flag = 0;
    MRSCont.opts.exportParams.path = {};
end


%%% 4. SAVE SETTINGS & STAT FILE INTO MRSCONT  %%%
% Parse the sequence type entry
switch seqType
    case 'unedited'
        MRSCont.flags.isUnEdited    = 1;
        MRSCont.opts.editTarget             = {'none'};
        gapFields = {'A','mm','ref','ref_mm','w'};
        for gg = 1:length(gapFields)
            if ~isfield(MRSCont.opts.fit, 'GAP') || ~isfield(MRSCont.opts.fit.GAP, gapFields{gg})
                MRSCont.opts.fit.GAP.(gapFields{gg}) = [];
            end
        end
        if ~isfield(MRSCont.opts.fit, 'MeanMM')
            MRSCont.opts.fit.MeanMM = 0;
        end
    case 'MEGA'
        MRSCont.flags.isMEGA        = 1;
        if exist('editTarget','var')
            MRSCont.opts.editTarget             = editTarget;
        else
            MRSCont.opts.editTarget = {'GABA'};
        end
        if isfield(opts.fit, 'coMM3')
            MRSCont.opts.fit.coMM3 = opts.fit.coMM3;
            MRSCont.opts.fit.FWHMcoMM3 = opts.fit.FWHMcoMM3;
        else
            MRSCont.opts.fit.coMM3 = 'none';
            MRSCont.opts.fit.FWHMcoMM3 = 14;
        end
        if isfield(MRSCont.opts.fit, 'FWHMcoMM3')
            if isempty(MRSCont.opts.fit.FWHMcoMM3)
                MRSCont.opts.fit.FWHMcoMM3 = 14;
            end
        end
        if ~isfield(MRSCont.opts.fit, 'GAP')
            MRSCont.opts.fit.GAP.A = [];
            MRSCont.opts.fit.GAP.diff1 = [];
            MRSCont.opts.fit.GAP.A_mm = [];
            MRSCont.opts.fit.GAP.diff1_mm = [];
            MRSCont.opts.fit.GAP.ref = [];
            MRSCont.opts.fit.GAP.ref_mm = [];
            MRSCont.opts.fit.GAP.w = [];
        else if ~isfield(MRSCont.opts.fit.GAP, 'A')
                MRSCont.opts.fit.GAP.A = [];
            end
            if ~isfield(MRSCont.opts.fit.GAP, 'diff1')
                MRSCont.opts.fit.GAP.diff1 = [];
            end
        end
        if ~isfield(MRSCont.opts.fit, 'MeanMM')
            MRSCont.opts.fit.MeanMM = 0;
        end
    case 'HERMES'
        MRSCont.flags.isHERMES      = 1;
        if exist('editTarget','var')
            MRSCont.opts.editTarget             = editTarget;
        else
            MRSCont.opts.editTarget = {'GABA','GSH'};
        end
        if isfield(opts.fit, 'coMM3')
            MRSCont.opts.fit.coMM3 = opts.fit.coMM3;
            MRSCont.opts.fit.FWHMcoMM3 = opts.fit.FWHMcoMM3;
        else
            MRSCont.opts.fit.coMM3 = 'freeGauss';
            MRSCont.opts.fit.FWHMcoMM3 = 14;
        end
        if ~isfield(MRSCont.opts.fit, 'GAP')
            MRSCont.opts.fit.GAP.sum = [];
            MRSCont.opts.fit.GAP.diff1 = [];
            MRSCont.opts.fit.GAP.diff2 = [];
            MRSCont.opts.fit.GAP.diff3 = [];
        else if ~isfield(MRSCont.opts.fit.GAP, 'sum')
                MRSCont.opts.fit.GAP.sum = [];
            end
            if ~isfield(MRSCont.opts.fit.GAP, 'diff1')
                MRSCont.opts.fit.GAP.diff1 = [];
            end
            if ~isfield(MRSCont.opts.fit.GAP, 'diff2')
                MRSCont.opts.fit.GAP.diff2 = [];
            end
            if ~isfield(MRSCont.opts.fit.GAP, 'diff3')
                MRSCont.opts.fit.GAP.diff3 = [];
            end
        end
        if ~isfield(MRSCont.opts.fit, 'MeanMM')
            MRSCont.opts.fit.MeanMM = 0;
        end
    case 'HERCULES'
        MRSCont.flags.isHERCULES    = 1;
        if exist('editTarget','var')
            MRSCont.opts.editTarget             = editTarget;
        else
            MRSCont.opts.editTarget = {'GABA','GSH'};
        end
        if isfield(opts.fit, 'coMM3')
            MRSCont.opts.fit.coMM3 = opts.fit.coMM3;
            if isfield(opts.fit, 'FWHMcoMM3')
                MRSCont.opts.fit.FWHMcoMM3 = opts.fit.FWHMcoMM3;
            end
        else
            MRSCont.opts.fit.coMM3 = 'freeGauss';
            MRSCont.opts.fit.FWHMcoMM3 = 14;
        end
        if ~isfield(MRSCont.opts.fit, 'GAP')
            MRSCont.opts.fit.GAP.sum = [];
            MRSCont.opts.fit.GAP.diff1 = [];
            MRSCont.opts.fit.GAP.diff2 = [];
        else if ~isfield(MRSCont.opts.fit.GAP, 'sum')
                MRSCont.opts.fit.GAP.sum = [];
            end
            if ~isfield(MRSCont.opts.fit.GAP, 'diff1')
                MRSCont.opts.fit.GAP.diff1 = [];
            end
            if ~isfield(MRSCont.opts.fit.GAP, 'diff2')
                MRSCont.opts.fit.GAP.diff2 = [];
            end
        end
        if ~isfield(MRSCont.opts.fit, 'MeanMM')
            MRSCont.opts.fit.MeanMM = 0;
        end
    otherwise
        error('Invalid job file! seqType must be ''unedited'', ''MEGA'', ''HERMES'', or ''HERCULES''.');
end

% AUtomatically check whehther LCModel is used and turn on RAW export
if strcmp(MRSCont.opts.fit.method, 'LCModel')
    MRSCont.opts.saveLCM = 1;
end

% Osprey_gLCM requires model procedures. If none are given in the job
% file, use the sequence-specific defaults shipped with Osprey.
if strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    hasMMData = exist('files_mm','var') && ~isempty(files_mm);
    [defaultMP] = osp_jobDefaultModelProcedure(seqType, MRSCont.opts.editTarget, hasMMData);
    mpNames = {'metab','ref','w','mm'};
    for mm = 1:length(mpNames)
        if ~isfield(MRSCont.opts.fit, 'ModelProcedure') || ~isfield(MRSCont.opts.fit.ModelProcedure, mpNames{mm}) ...
                || localIsEmptyEntry(MRSCont.opts.fit.ModelProcedure.(mpNames{mm}))
            if isfield(MRSCont.opts.fit, 'ModelProcedure') && isfield(MRSCont.opts.fit.ModelProcedure, mpNames{mm}) ...
                    && ~isempty(MRSCont.opts.fit.ModelProcedure.(mpNames{mm})) && ~isempty(defaultMP.(mpNames{mm}))
                % e.g. {which('doesNotExist.json')} in a .m job. (Warnings
                % are switched off globally above, so enable this one.)
                ws = warning('on', 'OspreyJob:emptyModelProcedure');
                warning('OspreyJob:emptyModelProcedure', ...
                    'The model procedure(s) for ''%s'' resolved to empty file names; using the Osprey defaults instead.', mpNames{mm});
                warning(ws);
            end
            MRSCont.opts.fit.ModelProcedure.(mpNames{mm}) = defaultMP.(mpNames{mm});
        else
            % Resolve model procedures given by name only (e.g.
            % '1Step_water.json') relative to the Osprey defaults folder
            MRSCont.opts.fit.ModelProcedure.(mpNames{mm}) = ...
                localResolveModelProcedure(MRSCont.opts.fit.ModelProcedure.(mpNames{mm}), mpNames{mm});
        end
    end
end

% Parse the data scenario entry
if exist('dataScenario','var')
    switch dataScenario
        case 'invivo'
            MRSCont.flags.isPhantom = 0;
        case 'phantom'
            MRSCont.flags.isPhantom = 1;
            % If phantom data are used, override some default fit options
            MRSCont.opts.fit.bLineKnotSpace = 1.0;
            MRSCont.opts.fit.fitMM          = 0;
        case 'Series'
            MRSCont.flags.isSERIES = 1; 
            MRSCont.flags.isPhantom = 0;
        otherwise
            MRSCont.flags.isPhantom = 0;
            warning('Data scenario must be ''invivo'' or ''phantom'' in the job file, and has been set to ''invivo'' (default).');
    end
else
    MRSCont.flags.isPhantom = 0;
    warning('Data scenario must be ''invivo'' or ''phantom'' in the job file, and has been set to ''invivo'' (default).');
end

% Parse the multi voxel entry
if exist('MultiVoxel','var')
    switch MultiVoxel
        case 'PRIAM'
            MRSCont.flags.isPRIAM = 1;
            MRSCont.SENSE = cell(length(priam_offset));
            for kk = 1:length(priam_offset)
                MRSCont.SENSE{kk}.priam_offset = priam_offset{kk};
                MRSCont.SENSE{kk}.priam_direction = priam_direction{kk};
            end

        case 'MRSI'
            MRSCont.flags.isMRSI = 1;
        case 'SVS'
            % single-voxel spectroscopy (default)
        otherwise
            warning('Multi voxel must be ''PRIAM'' or ''MRSI''in the job file, and has been set to ''single voxel'' (default).');
    end
    if ~isfield(MRSCont.opts, 'MoCo')
        MRSCont.opts.MoCo.target = 'none';
        MRSCont.opts.MoCo.thresh.thresh = 0.8;
        MRSCont.opts.MoCo.thresh.ph_thresh = 0.9;
        MRSCont.opts.MoCo.thresh.last_resort_thresh = 0.6;    
    end
    if ~isfield(MRSCont.opts.MoCo, 'target')
        MRSCont.opts.MoCo.target = 'full';
    end
    if ~isfield(MRSCont.opts.MoCo, 'thresh')
        MRSCont.opts.MoCo.thresh.thresh = 0.8;
        MRSCont.opts.MoCo.thresh.ph_thresh = 0.9;
        MRSCont.opts.MoCo.thresh.last_resort_thresh = 0.6;  
    end
end

% Parse spectral registration entry
if ~isfield(MRSCont.opts,'SpecReg')
    MRSCont.opts.SpecReg = 'RobSpecReg';
    warning('Spectral registration must be ''RobSpecReg'', ''ProbSpecReg'', ''RestrSpecReg'' or ''none'' in the job file, and has been set to ''RobSpecReg'' (default).');
end

if exist('file_stat','var')
    if ~isempty(file_stat)
        MRSCont.file_stat = file_stat;
        MRSCont.flags.hasStatfile = 1;
    else
        MRSCont.flags.hasStatfile = 0;
    end
else
    MRSCont.flags.hasStatfile = 0;
end

%Change deface option for images
if isfield(opts, 'img')
   if isfield(opts.img, 'deface')
        MRSCont.opts.img.deface = opts.img.deface;
   end
end

%%% 5. SAVE FILE/FOLDER NAMES INTO MRSCONT %%%
% Make sure that the mandatory fields (metabolite data; output folder) are
% included in the job file.
if exist('files','var')
    MRSCont.files = cellfun(@strtrim,files,'UniformOutput',false);
else
    error('Invalid job file! A job file needs to contain at least metabolite data in the field ''files''.');
end
if exist('files_mm','var')   %re_mm Adding functionality for MM
    MRSCont.files_mm = cellfun(@strtrim,files_mm,'UniformOutput',false);   %re_mm
else
    MRSCont.files_mm = {};
end   %re_mm
if exist('files_mm_ref','var')
    MRSCont.files_mm_ref = cellfun(@strtrim,files_mm_ref,'UniformOutput',false);
else
    MRSCont.files_mm_ref = {};
end
if exist('files_ref','var')
    MRSCont.files_ref = cellfun(@strtrim,files_ref,'UniformOutput',false);
else
    MRSCont.files_ref = {};
end
if exist('files_w','var')
    MRSCont.files_w = cellfun(@strtrim,files_w,'UniformOutput',false);
else
    MRSCont.files_w = {};
end
if exist('files_nii','var') && ~isempty(files_nii)
    MRSCont.files_nii = cellfun(@strtrim,files_nii,'UniformOutput',false);
else
    MRSCont.files_nii = {};
end
if exist('files_seg','var')
    MRSCont.files_seg = cellfun(@strtrim,files_seg,'UniformOutput',false);
else
    MRSCont.files_seg = {};
end
if exist('files_sense','var')
    MRSCont.files_sense = cellfun(@strtrim,files_sense,'UniformOutput',false);
else
    MRSCont.files_sense = {};
end
if exist('outputFolder','var')
    MRSCont.outputFolder = outputFolder;
else
    error('Invalid job file! A job file needs to specify an output folder.');
end

% Check that each array has an identical number of entries
fieldNames = {'files', 'files_ref', 'files_w','files_mm','files_mm_ref', 'files_nii', 'files_seg', 'files_sense'};
ctr = 0;
for kk = 1:length(fieldNames)
    if isfield(MRSCont, fieldNames{kk})
        if ~isempty(MRSCont.(fieldNames{kk}))
            ctr = ctr + 1;
            whichFieldNames{ctr} = fieldNames{kk};
            numDataSets(ctr)     = length(MRSCont.(fieldNames{kk}));
        end
    end
end

% Check whether the number of entries is identical
isUnique = unique(numDataSets);
if length(isUnique) ~= 1
    msg = fprintf('''%s'' has %i entries, but ', whichFieldNames{1}, numDataSets(1));
    for ll = 2:length(whichFieldNames)
        msg2 = fprintf(' ''%s'' has %i entries, ', whichFieldNames{ll}, numDataSets(ll));
        msg = strcat(msg,msg2);
    end

    error('MyComponent:invalidJob', ['Invalid job file! ' msg '\b.']);
end


%%% 6. SET UP DEFAULT OSPREY COLORMAP AND GUI flag %%%
% Default colormap
colormap.Background     = [255/255 254/255 254/255];
colormap.LightAccent    = [110/255 136/255 164/255];
colormap.Foreground     = [11/255 71/255 111/255];
colormap.Accent         = [254/255 186/255 47/255];
MRSCont.colormap        = colormap;
MRSCont.flags.isGUI     = GUI;

%%% 7. SET FLAGS AND VERSION %%%
MRSCont.flags.didJob        = 1;
MRSCont.loadedJob           = jobFile;
MRSCont.ver.Osp             = ['Osprey ' VersionStruct.Version];


%%% 8. CHECK IF OUTPUT STRUCTURE ALREADY EXISTS IN OUTPUT FOLDER %%%
% Determine output folder
if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end
[~,jobfilename,jobfileext]  = fileparts(jobFile);
outputFile                  = strrep([jobfilename jobfileext], jobfileext, '.mat');
MRSCont.outputFile          = outputFile;
MRSCont.flags.speedUp        = 0;
if ~GUI
    if exist(fullfile(outputFolder, outputFile), 'file') == 2
        switch debug
            case '00'
                fprintf('Your selected output folder ''%s'' already contains an Osprey output structure: \t%s.\n', outputFolder, outputFile);
                fprintf('You are about to load the job: \t%s.\n', jobFile);
                askOverWriteJob = input('Do you want to overwrite the existing job (y/n)? (Warning: This will delete all data in the data container! You can load the existing container by typing n)   [y]   ','s');
            case '11'
                askOverWriteJob = 'y';
            case '01'
                askOverWriteJob = 'n';
        end
        if isempty(askOverWriteJob)
            askOverWriteJob = 'y';
        end
        if askOverWriteJob=='n' || askOverWriteJob=='N'
            switch debug
                case '00'
                     fprintf('You are about to load the job: \t%s.\nIf new files were added they will be attached, otherwise the MRS Container will just be loaded.\nIf you want to change analysis parameters on an exisiting set of files add the location of an existing MRS Container during the call.\n', jobFile);
                     askloadMRSCont = input('Do you want to load the corresponding MRS Container and attach new files (y/n)? [y]   ','s');
                case '01'
                askloadMRSCont = 'y';
            end    
             if isempty(askloadMRSCont)
                askloadMRSCont = 'y';
             end 
             if askloadMRSCont=='n' || askloadMRSCont=='N'
                disp('Aborted! No new job loaded.');
                return;
                else if askloadMRSCont=='y' || askloadMRSCont=='Y'
                        MRSContNew = MRSCont;
                        load(fullfile(outputFolder, outputFile));
                        kk = 1;
                        while (isempty(setdiff(MRSCont.files(kk),MRSContNew.files(kk))))
                            kk = kk + 1;
                            if kk > length(MRSCont.files)
                                kk = kk - 1; 
                                break
                            end
                        end
                        if ~isempty(setdiff(MRSCont.files(kk),MRSContNew.files(kk)))
                            error('The order of the input files must not change. Please append new files at the end of the list');
                        end
                        if length(MRSCont.files) ~= length(MRSContNew.files)
                             MRSCont.files = MRSContNew.files;
                            if isfield(MRSCont,'files_ref')
                                MRSCont.files_ref = MRSContNew.files_ref;
                            end
                            if isfield(MRSCont,'files_w')
                                MRSCont.files_w = MRSContNew.files_w;
                            end
                            if isfield(MRSCont,'files_nii')
                                MRSCont.files_nii = MRSContNew.files_nii;
                            end
                            if isfield(MRSCont,'files_seg')
                                MRSCont.files_seg = MRSContNew.files_seg;
                            end
                            if isfield(MRSCont,'files_sense')
                                MRSCont.files_sense = MRSContNew.files_sense;
                            end
                        end
                        MRSCont.flags.speedUp        = 1;
                    end
             end
        elseif askOverWriteJob=='y' || askOverWriteJob=='Y'            
            delete(fullfile(outputFolder, 'LogFile.txt'));   
            diary(fullfile(outputFolder, 'LogFile.txt'));
            disp('Continue with loading new job, overwriting existing job.');
            fprintf('%s\n', jobFile);
            fprintf(['Timestamp %s ' MRSCont.ver.Osp '\n'], datestr(now,'mmmm dd, yyyy HH:MM:SS'));
        end
    else
        diary(fullfile(outputFolder, 'LogFile.txt'));
        fprintf('%s\n', jobFile);
        fprintf(['Timestamp %s ' MRSCont.ver.Osp '\n'], datestr(now,'mmmm dd, yyyy HH:MM:SS'));
    end
else
    opts.Interpreter = 'tex';
    opts.Default = 'Yes';
    if exist(fullfile(outputFolder, outputFile), 'file') == 2
        switch debug
            case '00'
                askOverWriteJob = questdlg({['Your selected output folder already contains an Osprey output structure: \bf' outputFile], ...
                                              ['\rmYou are about to load the job: \bf', strrep(outputFile,'.mat','.m')], ...
                                              '\rmDo you want to overwrite the existing job?',...
                                              '(Warning\rm: This will delete all data in the data container!)',...
                                              'You can load the existing MRS container by clicking No'}, ...
                'Load jobFile', 'Yes','No', opts);
            case '11'
                askOverWriteJob = 'Yes';
            case '01'
                askOverWriteJob = 'No';
        end
        if strcmp(askOverWriteJob, 'No')
            switch debug
                case '00'
                 askloadMRSCont = questdlg( {['You are about to load the job: \bf', strrep(outputFile,'.mat','.m')], ...
                                             '\rmIf new files were added they will be attached, otherwise the MRS Container will just be loaded.', ...
                                             '\rmIf you want to change analysis parameters on an exisiting set of files add a existing MRS Container in the dialog', ...
                                             '\rmDo you want to load the corresponding MRS Container and attach new files?'}, ...
                                              'Load MRS Container', 'Yes','No',opts);
                case '01'
                    askloadMRSCont = 'Yes';
            end 

             if strcmp(askloadMRSCont, 'No')
                disp('Aborted! No new job loaded.');
                return;
                else if strcmp(askloadMRSCont, 'Yes')
                        MRSContNew = MRSCont;
                        load(fullfile(outputFolder, outputFile));
                        kk = 1;
                        while (isempty(setdiff(MRSCont.files(kk),MRSContNew.files(kk))))
                            kk = kk + 1;
                            if kk > length(MRSCont.files)
                                kk = kk - 1; 
                                break
                            end
                        end
                        if ~isempty(setdiff(MRSCont.files(kk),MRSContNew.files(kk)))
                            error('The order of the input files must not change. Please append new files at the end of the list');
                        end
                        if length(MRSCont.files) ~= length(MRSContNew.files)
                             MRSCont.files = MRSContNew.files;
                            if isfield(MRSCont,'files_ref')
                                MRSCont.files_ref = MRSContNew.files_ref;
                            end
                            if isfield(MRSCont,'files_w')
                                MRSCont.files_w = MRSContNew.files_w;
                            end
                            if isfield(MRSCont,'files_mm')
                                MRSCont.files_mm = MRSContNew.files_mm;
                            end
                            if isfield(MRSCont,'files_mm_ref')
                                MRSCont.files_mm_ref = MRSContNew.files_mm_ref;
                            end
                            if isfield(MRSCont,'files_nii')
                                MRSCont.files_nii = MRSContNew.files_nii;
                            end
                            if isfield(MRSCont,'files_seg')
                                MRSCont.files_seg = MRSContNew.files_seg;
                            end
                            if isfield(MRSCont,'files_sense')
                                MRSCont.files_sense = MRSContNew.files_sense;
                            end
                        end
                        MRSCont.flags.speedUp        = 1;
                    end
             end
            elseif strcmp(askOverWriteJob, 'Yes')
                delete(fullfile(outputFolder, 'LogFile.txt'));
                diary(fullfile(outputFolder, 'LogFile.txt'));
                disp('Continue with loading new job, overwriting existing job.');
                fprintf('%s\n', jobFile);
                fprintf(['Timestamp %s ' MRSCont.ver.Osp '\n'], datestr(now,'mmmm dd, yyyy HH:MM:SS'));
        end
    else
    diary(fullfile(outputFolder, 'LogFile.txt'));
    fprintf('%s\n', jobFile);
    fprintf(['Timestamp %s ' MRSCont.ver.Osp  '\n'], datestr(now,'mmmm dd, yyyy HH:MM:SS'));
    end
end
MRSCont.nDatasets = size(MRSCont.files,2);
%%% 8. SAVE THE OUTPUT STRUCTURE TO THE OUTPUT FOLDER %%%
% Add a save dummy with the GUI flag turned off
saveMRSCont = MRSCont;
MRSCont.flags.isGUI = 0;
MRSCont.flags.isToolChecked = 0;
save(fullfile(outputFolder, outputFile), 'MRSCont');
MRSCont = saveMRSCont;

% Close any remaining open figures
diary off
close all;

end


%%% LOCAL FUNCTIONS %%%
function val = localNum(val)
% Convert job-file values to numbers. Older JSON job files store numbers
% and flags as strings ("1", "0.5"); newer ones use native JSON numbers.
if ischar(val) || isstring(val)
    val = str2num(char(val)); %#ok<ST2NM> (supports '[0 1]' vectors)
elseif iscell(val)
    val = cellfun(@localNum, val);
elseif islogical(val)
    val = double(val);
end
end

function list = localFileList(list)
% Normalize a JSON file list to a 1 x nDatasets cell array. Entries can be
% strings, or arrays of strings (multiple files per dataset).
if ischar(list) || isstring(list)
    list = cellstr(list);
end
if isempty(list)
    list = {};
    return
end
for ii = 1:numel(list)
    if iscell(list{ii})
        list{ii} = reshape(list{ii}, 1, []);
    end
end
list = reshape(list, 1, []);
end

function list = localSegList(list)
% Normalize external segmentation files to a 1 x nDatasets cell array,
% where each entry is a 1x3 (GM, WM, CSF) or 1x1 (4D NIfTI) cellstr.
if ischar(list) || isstring(list)
    list = {cellstr(list)};
end
if isempty(list)
    list = {};
    return
end
if iscellstr(list)
    % A flat list of strings is interpreted as one (4D) segmentation file
    % per dataset. Use nested arrays [["c1","c2","c3"], ...] for separate
    % GM/WM/CSF files.
    % wrap each file into its own 1x1 cell (one 4D file per dataset)
    list = cellfun(@(x) {x}, reshape(list, 1, []), 'UniformOutput', false);
    return
end
for ii = 1:numel(list)
    list{ii} = reshape(cellstr(list{ii}), 1, []);
end
list = reshape(list, 1, []);
end

function val = localFirst(val)
% Return a single string from a JSON string or array of strings
if iscell(val)
    if isempty(val)
        val = '';
    else
        val = val{1};
    end
end
val = char(val);
end

function tf = localIsEmptyEntry(mp)
% True if a model-procedure slot is unset: [], {}, '' or a cell of only ''
tf = isempty(mp) || (iscell(mp) && all(cellfun(@(x) isempty(x), mp)));
end

function mp = localResolveModelProcedure(mp, slot)
% Resolve model-procedure entries that are not full paths: first relative
% to the Osprey default model procedures, then on the MATLAB path. Entries
% that cannot be resolved (e.g. a which() call on a non-existing file in a
% .m job, which returns '') raise an error here instead of failing later
% inside the fit.
if ischar(mp) || isstring(mp)
    mp = cellstr(mp);
end
defaultFolder = osp_jobModelProcedureFolder();
for ii = 1:numel(mp)
    if ~ischar(mp{ii}) || isempty(mp{ii})
        error('OspreyJob:missingModelProcedure', ...
            ['Model procedure %d for ''%s'' is empty. This usually means that a which() call ' ...
             'in the job file points to a model-procedure JSON file that does not exist ' ...
             '(see %s for the available defaults).'], ii, slot, defaultFolder);
    end
    if isfile(mp{ii})
        continue
    end
    candidate = fullfile(defaultFolder, mp{ii});
    if isfile(candidate)
        mp{ii} = candidate;
    elseif ~isempty(which(mp{ii}))
        mp{ii} = which(mp{ii});
    else
        error('OspreyJob:missingModelProcedure', ...
            'Model procedure %d for ''%s'' not found: %s', ii, slot, mp{ii});
    end
end
end
