function issues = osp_jobValidate(job, checkFiles)
%% issues = osp_jobValidate(job, checkFiles)
%   Validates an Osprey job specification (see osp_jobDefaults) before it
%   is written to disk.
%
%   INPUTS:
%       job         = Osprey job specification struct
%       checkFiles  = (optional, default true) check that the referenced
%                     files and folders exist
%
%   OUTPUTS:
%       issues      = struct array with fields
%                       .severity  'error' | 'warning' | 'info'
%                       .section   'Study' | 'Datasets' | 'Processing' |
%                                  'Fitting' | 'Quantification' | 'Output'
%                       .message   description
%                     Jobs with any 'error' issue cannot be run by Osprey.
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

if nargin < 2
    checkFiles = true;
end
[defaults, catalog] = osp_jobDefaults;
fn = fieldnames(defaults);
for ii = 1:numel(fn)
    if ~isfield(job, fn{ii})
        job.(fn{ii}) = defaults.(fn{ii});
    end
end

issues = struct('severity', {}, 'section', {}, 'message', {});
    function add(sev, sec, varargin)
        % Append an issue (severity, section, formatted message) to the list.
        issues(end+1) = struct('severity', sev, 'section', sec, 'message', sprintf(varargin{:}));
    end

%%% STUDY %%%
if ~any(strcmp(job.seqType, catalog.seqType.items))
    add('error', 'Study', 'Unknown sequence type ''%s''.', job.seqType);
end
tgt = cellstr(job.editTarget);
switch job.seqType
    case 'MEGA'
        if numel(tgt) ~= 1 || strcmp(tgt{1}, 'none')
            add('error', 'Study', 'MEGA editing requires exactly one editing target.');
        elseif ~any(strcmp(tgt{1}, {'GABA','Lac'})) && strcmp(job.method, 'Osprey_gLCM')
            add('info', 'Study', 'There is no dedicated default gLCM model procedure for MEGA-%s; the GABA model procedures are suggested. Please check the model procedures.', tgt{1});
        end
    case {'HERMES', 'HERCULES'}
        if numel(tgt) ~= 2
            add('error', 'Study', '%s editing requires two editing targets.', job.seqType);
        end
end
if ~any(strcmp(job.dataScenario, catalog.dataScenario.items))
    add('error', 'Study', 'Unknown data scenario ''%s''.', job.dataScenario);
elseif strcmp(job.dataScenario, 'phantom')
    add('info', 'Study', 'For phantom data Osprey sets the baseline knot spacing to 1 ppm and disables MM/lipid basis functions.');
end

%%% DATASETS %%%
ds  = job.datasets;
nDs = numel(ds);
if nDs == 0
    add('error', 'Datasets', 'Add at least one dataset.');
else
    roles = catalog.roles;
    for rr = 1:size(roles, 1)
        role  = roles{rr, 1};
        label = roles{rr, 3};
        % which datasets provide this role
        has   = arrayfun(@(d) ~isempty(d.(role)), ds);
        if strcmp(role, 'metab')
            if ~all(has)
                add('error', 'Datasets', 'Metabolite data missing for dataset(s) %s.', idxList(find(~has)));
            end
        elseif any(has) && ~all(has)
            add('error', 'Datasets', '%s is given for some but not all datasets (missing: %s). Osprey requires either all or none.', label, idxList(find(~has)));
        end
        if strcmp(role, 'seg')
            % number of segmentation files per dataset
            nSeg = arrayfun(@(d) numel(cellstr(d.seg)), ds(has));
            if any(nSeg ~= 1 & nSeg ~= 3)
                add('error', 'Datasets', 'External segmentation needs 3 files (GM, WM, CSF) or one 4D file per dataset.');
            end
        end
        if checkFiles && any(has)
            missing = [];
            for kk = find(has)
                vals = cellstr(ds(kk).(role));
                for vv = 1:numel(vals)
                    if ~isempty(vals{vv}) && ~isfile(vals{vv}) && ~isfolder(vals{vv})
                        missing(end+1) = kk; %#ok<AGROW>
                        break
                    end
                end
            end
            if ~isempty(missing)
                add('error', 'Datasets', '%s: file not found for dataset(s) %s.', label, idxList(missing));
            end
        end
    end
    hasMM = any(arrayfun(@(d) ~isempty(d.mm), ds));
end
if nDs == 0
    hasMM = false;
end

%%% PROCESSING %%%
for fld = {'ECCmetab', 'ECCmm'}
    n = numel(job.(fld{1}));
    if n ~= 1 && n ~= nDs
        add('error', 'Processing', '%s needs either one value or one value per dataset (%d).', fld{1}, nDs);
    end
end
if ~any(strcmp(job.SpecReg, catalog.SpecReg.items))
    add('error', 'Processing', 'Unknown spectral registration method ''%s''.', job.SpecReg);
end

%%% FITTING %%%
if strcmp(job.method, 'Osprey')
    add('error', 'Fitting', 'The legacy ''Osprey'' fitting method is no longer supported. Use ''Osprey_gLCM'' or ''LCModel''.');
elseif ~any(strcmp(job.method, catalog.method.items))
    add('error', 'Fitting', 'Unknown fitting method ''%s''.', job.method);
end
if numel(job.range) ~= 2 || job.range(1) >= job.range(2)
    add('error', 'Fitting', 'Metabolite fit range must be [low high] with low < high.');
end
if numel(job.rangeWater) ~= 2 || job.rangeWater(1) >= job.rangeWater(2)
    add('error', 'Fitting', 'Water fit range must be [low high] with low < high.');
end
if ~isscalar(job.bLineKnotSpace) || ~(job.bLineKnotSpace > 0)
    add('error', 'Fitting', 'Baseline knot spacing must be a positive number (or Inf).');
end
if ~isempty(job.basisSet) && checkFiles && ~isfile(job.basisSet) && ~isfolder(job.basisSet)
    add('error', 'Fitting', 'Basis set not found: %s', job.basisSet);
end
inc = cellstr(job.includeMetabs);
if isempty(inc) || (numel(inc) == 1 && isempty(inc{1}))
    add('error', 'Fitting', 'Select at least one basis function (or ''default'').');
end
switch job.method
    case 'LCModel'
        if isempty(job.basisSet) || isfolder(job.basisSet)
            add('error', 'Fitting', 'LCModel requires a basis set file (.basis or .mat).');
        end
        if ~isempty(job.controlFile) && checkFiles && ~isfile(job.controlFile)
            add('error', 'Fitting', 'LCModel control file not found: %s', job.controlFile);
        end
        if ~isempty(job.customLCModelBinary) && checkFiles && ~isfile(job.customLCModelBinary)
            add('error', 'Fitting', 'Custom LCModel binary not found: %s', job.customLCModelBinary);
        end
    case 'Osprey_gLCM'
        mp = job.ModelProcedure;
        [~, specLabels] = osp_jobDefaultModelProcedure(job.seqType, job.editTarget, hasMM);
        nMetab = 0;
        if isfield(mp, 'metab'), nMetab = numel(mp.metab); end
        if nMetab == 0
            add('error', 'Fitting', 'Osprey_gLCM needs at least one metabolite model procedure.');
        elseif nMetab < numel(specLabels)
            add('warning', 'Fitting', 'Expected %d metabolite model procedures (%s) for %s data, found %d.', ...
                numel(specLabels), strjoin(specLabels, ', '), job.seqType, nMetab);
        end
        if hasMM && (~isfield(mp, 'mm') || isempty(mp.mm))
            add('error', 'Fitting', 'Metabolite-nulled data are supplied: a model procedure for the MM spectrum is required.');
        end
        if checkFiles
            for f = {'metab', 'ref', 'w', 'mm'}
                if isfield(mp, f{1})
                    files = cellstr(mp.(f{1}));
                    for ii = 1:numel(files)
                        if ~isempty(files{ii}) && ~isfile(files{ii}) && ~isfile(fullfile(osp_jobModelProcedureFolder, files{ii}))
                            add('error', 'Fitting', 'Model procedure (%s) not found: %s', f{1}, files{ii});
                        end
                    end
                end
            end
        end
end

%%% QUANTIFICATION %%%
if ~isempty(job.file_stat) && checkFiles && ~isfile(job.file_stat)
    add('error', 'Quantification', 'Statistics file not found: %s', job.file_stat);
end
if job.RelaxationAtlasAge && isempty(job.file_stat)
    add('warning', 'Quantification', 'Age-dependent relaxation correction needs an age column in a statistics file.');
end

%%% OUTPUT %%%
if isempty(strtrim(job.outputFolder))
    add('error', 'Output', 'Specify an output folder.');
end
% the job name must be a plain file name (letters, digits, _ and -)
if isempty(strtrim(job.jobName)) || ~isvarname(regexprep(['a' job.jobName], '[-]', '_'))
    add('error', 'Output', 'The job name must be a valid file name (letters, digits, underscores, dashes).');
end
end

function s = idxList(idx)
    % Format dataset indices as a comma-separated list, e.g. "1, 3".
s = strjoin(arrayfun(@num2str, idx, 'UniformOutput', false), ', ');
end
