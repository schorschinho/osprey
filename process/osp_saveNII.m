function [MRSCont] = osp_saveNII(MRSCont)
%% [MRSCont] = osp_saveNII(MRSCont)
%   This function writes all processed MRS data to NIfTI-MRS files.
%   
%   One file is produced for unedited MRS data (PRESS, sLASER, etc.), four 
%   files are produced for MEGA-edited data (A, B, sum, difference), and 
%   seven files are produced for HERMES/HERCULES-edited data
%   (A, B, C, D, sum, diff1, diff2).
%
%   If reference scans and short-TE water scans are provided, one file
%   is produced, independent of the type of sequence. In all cases, the
%   water scan will be the sum of all water-unsuppressed scans.
%
%   USAGE:
%       [MRSCont] = osp_saveNII(MRSCont);
%
%   INPUTS:
%       MRSCont     = Osprey MRS data container.
%
%   OUTPUTS:
%       MRSCont     = Osprey MRS data container.
%
%   AUTHOR:
%       Dr. Georg Oeltzschner (Johns Hopkins University, 2019-08-06)
%       goeltzs1@jhmi.edu
%   
%   CREDITS:    
%       This code is based on numerous functions from the FID-A toolbox by
%       Dr. Jamie Near (McGill University)
%       https://github.com/CIC-methods/FID-A
%       Simpson et al., Magn Reson Med 77:23-33 (2017)


% Set up saving location
saveDestination = fullfile(MRSCont.outputFolder, 'NIfTIMRS');
% Spectra with an 'extras' dimension (several scans per dataset) need a
% NIfTI-MRS label for that dimension
outputFunction = @(in, outfile, ~, ver) localWrite(in, outfile, ver);

%% Export files

% Loop over all datasets
for kk = 1:MRSCont.nDatasets(1)
    
    % Set up saving location
    if ~exist(saveDestination,'dir')
        mkdir(saveDestination);
    end
        
    % Write NIfTI-MRS files depending on sequence type
    % Get the input file name
    [path,filename,ext]       = fileparts(localDatasetFile(MRSCont.files, kk));
    if strcmp(ext, '.gz')
        % If compressed, remove the .nii part as well
        filename = strrep(filename, '.nii', '');
    end
    
    % For batch analysis, get the last three sub-folders (e.g. subject,
    % session, and scan)
    path_split          = regexp(path,filesep,'split');
    if length(path_split) >= 3
        if ~contains(filename,'ses')
            name = [path_split{end-2} '_' path_split{end-1} '_' path_split{end} '_' filename];
        else
            name = filename;
        end
    elseif length(path_split) == 2
        name = [path_split{end-1} '_' path_split{end} '_' filename];
    elseif length(path_split) == 1
        name = [path_split{1} '_' filename];
    end
    
    if MRSCont.flags.isUnEdited
        outfile         = fullfile(saveDestination, [name '_A.nii.gz']);
        RF              = outputFunction(MRSCont.processed.metab{kk},outfile,{},MRSCont.ver.Osp);
    elseif MRSCont.flags.isMEGA
        outfileA        = fullfile(saveDestination, [name '_A.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},1),outfileA,{},MRSCont.ver.Osp);
        outfileB        = fullfile(saveDestination, [name '_B.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},2),outfileB,{},MRSCont.ver.Osp);
        outfileDiff1    = fullfile(saveDestination, [name '_DIFF1.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},3),outfileDiff1,{},MRSCont.ver.Osp);
        outfileSum      = fullfile(saveDestination, [name '_SUM.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},4),outfileSum,{},MRSCont.ver.Osp);
    elseif MRSCont.flags.isHERMES || MRSCont.flags.isHERCULES
        outfileA        = fullfile(saveDestination, [name '_A.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},1),outfileA,{},MRSCont.ver.Osp);
        outfileB        = fullfile(saveDestination, [name '_B.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},2),outfileB,{},MRSCont.ver.Osp);
        outfileC        = fullfile(saveDestination, [name '_C.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},3),outfileC,{},MRSCont.ver.Osp);
        outfileD        = fullfile(saveDestination, [name '_D.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},4),outfileD,{},MRSCont.ver.Osp);
        outfileDiff1    = fullfile(saveDestination, [name '_DIFF1.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},5),outfileDiff1,{},MRSCont.ver.Osp);
        outfileDiff2    = fullfile(saveDestination, [name '_DIFF2.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},6),outfileDiff2,{},MRSCont.ver.Osp);
        outfileSum      = fullfile(saveDestination, [name '_SUM.nii.gz']);
        RF              = outputFunction(op_takesubspec(MRSCont.processed.metab{kk},7),outfileSum,{},MRSCont.ver.Osp);
    else
        error('No flag set for sequence type!');
    end
    
    % Check if reference scans exist, if so, write LCM .RAW file
    if MRSCont.flags.hasRef
        % Get the input file name. For GE, the water reference is
        % already contained in the P file.
        if strcmpi(MRSCont.vendor, 'GE')
            [path_ref,filename_ref,ext_ref]   = fileparts(localDatasetFile(MRSCont.files, kk));
        else
            [path_ref,filename_ref,ext_ref]   = fileparts(localDatasetFile(MRSCont.files_ref, kk));
        end
        if strcmp(ext_ref, '.gz')
            % If compressed, remove the .nii part as well
            filename_ref = strrep(filename_ref, '.nii', '');
        end
        % For batch analysis, get the last two sub-folders (e.g. site and
        % subject)
        path_ref_split          = regexp(path_ref,filesep,'split');
        if length(path_ref_split) >= 3
            name_ref = [path_ref_split{end-2} '_' path_ref_split{end-1} '_' path_ref_split{end} '_' filename_ref];
        elseif length(path_ref_split) == 2
            name_ref = [path_ref_split{end-1} '_' path_ref_split{end} '_' filename_ref];
        elseif length(path_ref_split) == 1
            name_ref = [path_ref_split{1} '_' filename_ref];
        end
        outfileRef      = fullfile(saveDestination, [name_ref '_REF.nii.gz']);
        RF              = outputFunction(MRSCont.processed.ref{kk},outfileRef,{},MRSCont.ver.Osp);
    end
    
    % Now do the same for the (short-TE) water signal
    if MRSCont.flags.hasWater
        % Get the input file name. For GE, the water and ecc reference is
        % already contained in the P file.
        if strcmpi(MRSCont.vendor, 'GE')
            [path_w,filename_w,ext_w]   = fileparts(localDatasetFile(MRSCont.files, kk));
        else
            [path_w,filename_w,ext_w]   = fileparts(localDatasetFile(MRSCont.files_w, kk));
        end
        % For batch analysis, get the last two sub-folders (e.g. site and
        % subject)
        if strcmp(ext_w, '.gz')
            % If compressed, remove the .nii part as well
            filename_w = strrep(filename_w, '.nii', '');
        end
        path_w_split          = regexp(path_w,filesep,'split');
        if length(path_w_split) >= 3
            name_w = [path_w_split{end-2} '_' path_w_split{end-1} '_' path_w_split{end} '_' filename_w];
        elseif length(path_w_split) == 2
            name_w = [path_w_split{end-1} '_' path_w_split{end} '_' filename_w];
        elseif length(path_w_split) == 1
            name_w = [path_w_split{1} '_' filename_w];
        end
        outfileW        = fullfile(saveDestination, [name_w '_W.nii.gz']);
        RF              = outputFunction(MRSCont.processed.w{kk},outfileW,{},MRSCont.ver.Osp);
    end
end

% Set exit flags
MRSCont.flags.didNIIWrite           = 1;

end

function RF = localWrite(in, outfile, ver)
% op_takesubspec leaves a singleton dimension where the sub-spectra were,
% so for multi-scan data (extras) the fids are [t x 1 x extras] while
% dims.extras still points to dimension 2. Drop the singleton dimension so
% that dims/sz match the data before writing.
if isfield(in.dims, 'extras') && in.dims.extras && ~in.dims.subSpecs && ~in.dims.averages && ~in.dims.coils
    sz = size(in.fids);
    keep = sz > 1;
    keep(1) = true;
    if nnz(keep) == 2 && size(in.fids, in.dims.extras) == 1
        in.fids  = reshape(in.fids, sz(keep));
        in.specs = reshape(in.specs, sz(keep));
        in.dims.extras = 2;
        in.sz = size(in.fids);
    end
end
RF = io_writeniimrs(in, outfile, localUserDimNames(in), ver);
end

function names = localUserDimNames(in)
% NIfTI-MRS labels for the user-defined dimensions present in IN, in the
% order io_writeniimrs expects them (subSpecs first, then extras).
names = {};
if isfield(in.dims, 'subSpecs') && in.dims.subSpecs
    names{end+1} = 'DIM_EDIT';
end
if isfield(in.dims, 'extras') && in.dims.extras
    names{end+1} = 'DIM_USER_0';
end
end

function file = localDatasetFile(list, kk)
% File of dataset KK. For multiple scans per dataset, OspreyJob stores the
% file lists as [scans x datasets] cell arrays; the output names are then
% derived from the first scan.
if size(list, 1) > 1 && size(list, 2) > 1
    file = list{1, kk};
else
    file = list{kk};
end
if iscell(file)
    file = file{1};
end
end