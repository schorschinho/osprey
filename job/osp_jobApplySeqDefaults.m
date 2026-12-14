function job = osp_jobApplySeqDefaults(job, what)
%% job = osp_jobApplySeqDefaults(job, what)
%   Updates sequence-dependent defaults of an Osprey job specification
%   after the sequence type, the editing target or the dataset list
%   changed. Mirrors the defaults applied by OspreyJob.m.
%
%   INPUTS:
%       job  = Osprey job specification (see osp_jobDefaults)
%       what = cellstr of items to update (default: all):
%                'editTarget'     - default editing target(s) for seqType
%                'MM3coModel'     - co-edited MM3 model for seqType
%                'ModelProcedure' - default gLCM model procedures
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

if nargin < 2
    what = {'editTarget', 'MM3coModel', 'ModelProcedure'};
end
what = cellstr(what);

if any(strcmp(what, 'editTarget'))
    switch job.seqType
        case 'unedited'
            job.editTarget = {'none'};
        case 'MEGA'
            if numel(job.editTarget) ~= 1 || strcmp(job.editTarget{1}, 'none')
                job.editTarget = {'GABA'};
            end
        case {'HERMES', 'HERCULES'}
            if numel(job.editTarget) ~= 2
                job.editTarget = {'GABA', 'GSH'};
            end
    end
end
if any(strcmp(what, 'MM3coModel'))
    switch job.seqType
        case {'HERMES', 'HERCULES'}
            job.MM3coModel = 'freeGauss';
        otherwise
            job.MM3coModel = 'none';
    end
end
if any(strcmp(what, 'ModelProcedure'))
    hasMM = ~isempty(job.datasets) && any(arrayfun(@(d) ~isempty(d.mm), job.datasets));
    job.ModelProcedure = osp_jobDefaultModelProcedure(job.seqType, job.editTarget, hasMM);
end
end
