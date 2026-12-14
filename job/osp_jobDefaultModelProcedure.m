function [mp, specLabels, folder] = osp_jobDefaultModelProcedure(seqType, editTarget, hasMM)
%% [mp, specLabels, folder] = osp_jobDefaultModelProcedure(seqType, editTarget, hasMM)
%   Returns the default Osprey_gLCM model-procedure files for a given
%   sequence type, as used by the example job files in /exampledata/.
%
%   INPUTS:
%       seqType    = 'unedited', 'MEGA', 'HERMES', or 'HERCULES'
%       editTarget = cellstr of editing targets (e.g. {'GABA'})
%       hasMM      = true if metabolite-nulled data are supplied
%
%   OUTPUTS:
%       mp         = struct with cellstr fields metab, ref, w, mm holding
%                    full paths to model-procedure JSON files. metab has
%                    one entry per sub-spectrum to be modeled.
%       specLabels = cellstr with a label for each entry of mp.metab
%       folder     = folder containing the default model procedures
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

if nargin < 3, hasMM = false; end
if nargin < 2 || isempty(editTarget), editTarget = {'none'}; end
if ischar(editTarget), editTarget = {editTarget}; end

folder = osp_jobModelProcedureFolder();
f = @(name) fullfile(folder, name);

water = {f('1Step_water.json')};
mp = struct('metab', {{}}, 'ref', {water}, 'w', {water}, 'mm', {{}});

switch seqType
    case 'MEGA'
        if any(strcmpi(editTarget, 'Lac'))
            tgt = 'Lac';
        elseif any(strcmpi(editTarget, 'GSH'))
            tgt = 'GSH';
        else
            tgt = 'GABA';   % closest available default for PE editing
        end
        mp.metab   = {f(['3Step_Spline_invivo_MEGA-PRESS-' tgt '-off_Reg_Optim_Full_soft_constraint.json']), ...
                      f(['3Step_Spline_invivo_MEGA-PRESS-' tgt '-diff1_Reg_Optim_Full_soft_constraint.json'])};
        specLabels = {'off', 'diff1'};
    case {'HERMES', 'HERCULES'}
        mp.metab   = {f(['3Step_Spline_invivo_' seqType '-sum_Reg_Optim_Full_soft_constraint.json']), ...
                      f(['3Step_Spline_invivo_' seqType '-diff1_Reg_Optim_Full_soft_constraint.json']), ...
                      f(['3Step_Spline_invivo_' seqType '-diff2_Reg_Optim_Full_soft_constraint.json'])};
        specLabels = {'sum', 'diff1', 'diff2'};
    otherwise % unedited
        if hasMM
            mp.metab   = {f('3Step_Spline_invivo_Reg_Optim_Full_soft_constraint.json'), ...
                          f('3Step_Spline_invivo_Reg_Optim_Full_soft_constraint_MMexp.json'), ...
                          f('3Step_Spline_invivo_Reg_Optim_Full_soft_constraint_MMexp.json')};
            specLabels = {'A', 'A (with MMexp)', 'A (with mean MMexp)'};
        else
            mp.metab   = {f('3Step_Spline_invivo_Reg_Optim_Full_soft_constraint.json')};
            specLabels = {'A'};
        end
end

if hasMM
    mp.mm = {f('4Step_Spline_invivo_MM_invivo_Reg_Optim_Full.json')};
end
end
