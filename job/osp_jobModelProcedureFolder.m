function [folder, root] = osp_jobModelProcedureFolder()
%% [folder, root] = osp_jobModelProcedureFolder()
%   Returns the folder holding the default Osprey_gLCM model procedures
%   (folder) and the root model-procedures folder (root).
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

gLCMDir = fileparts(which('Osprey_gLCM'));
if isempty(gLCMDir)
    % Fall back to the location relative to this file
    ospDir  = fileparts(fileparts(mfilename('fullpath')));
    gLCMDir = fullfile(ospDir, 'libraries', 'FID-A', 'fitTools', 'fitModels', 'Osprey_gLCM');
end
root   = fullfile(gLCMDir, 'fitClass', 'model-procedures');
folder = fullfile(root, 'defaults');
end
