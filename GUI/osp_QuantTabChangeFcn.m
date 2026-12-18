function osp_QuantTabChangeFcn(src,~,gui)
%% osp_QuantTabChangeFcn
%   This function is triggered when the quantify tab is changed. It refreshes
%   the figure.
%
%
%   USAGE:
%       osp_QuantTabChangeFcn(src,~,gui);
%
%   INPUT:  src      = handle of the fit tabs
%           gui      = gui class containing all handles and the MRSCont             
%
%
%   AUTHORS:
%       Dr. Helge Zoellner (Johns Hopkins University, 2020-01-16)
%       hzoelln2@jhmi.edu
%
%   CREDITS:
%       This code is based on numerous functions from the FID-A toolbox by
%       Dr. Jamie Near (McGill University)
%       https://github.com/CIC-methods/FID-A
%       Simpson et al., Magn Reson Med 77:23-33 (2017)
%
%   HISTORY:
%       2020-01-16: First version of the code.
%%% 1. GET HANDLES %%%
    % User selected tab refreshs plot
    gui.quant.Selected.Model = src.Selection;
    MRSCont = getappdata(gui.figure,'MRSCont');
    if strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM') && ~(isfield(MRSCont.flags,'isMRSI') && MRSCont.flags.isMRSI)
        % Limits of the quantification result of the newly selected tab; keep
        % the current position where it exists there, clamp it where it does not
        qLim = osp_quantLimits(MRSCont, gui.quant.Names.Model{gui.quant.Selected.Model}, ...
                               [gui.info.nXvoxels gui.info.nYvoxels gui.info.nZvoxels]);
        gui.info.nXvoxels = qLim(1);
        gui.info.nYvoxels = qLim(2);
        gui.info.nZvoxels = qLim(3);
        gui.controls.act_x = min(gui.controls.act_x, max(qLim(1), 1));
        gui.controls.act_y = min(gui.controls.act_y, max(qLim(2), 1));
        gui.controls.act_z = min(gui.controls.act_z, max(qLim(3), 1));
        % Refresh the arrow buttons for the new limits (these handles point
        % to the last tab's controls, see osp_iniFitWindow)
        onOff = {'off','on'};
        try
            gui.controls.b_left_y.Enable  = onOff{(qLim(2) > 1) + 1};
            gui.controls.b_right_y.Enable = onOff{(qLim(2) > 1) + 1};
            gui.controls.b_left_z.Enable  = onOff{(qLim(3) > 1) + 1};
            gui.controls.b_right_z.Enable = onOff{(qLim(3) > 1) + 1};
        catch
        end
    end

%%% 2. UPDATE GUI %%%    
    osp_updateQuantifyWindow(gui);
end