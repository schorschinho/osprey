function osp_FitTabChangeFcn(src,~,gui)
%% osp_FitTabChangeFcn
%   This function is triggered when the fit tab is changed. It refreshes
%   the figure.
%
%
%   USAGE:
%       osp_FitTabChangeFcn(src,~,gui);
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
    MRSCont = getappdata(gui.figure,'MRSCont');  
    
    % Remember the position on the sub-tab that is being left
    osp_navMemory(gui, 'save', ['fit_' gui.fit.Names{gui.fit.Selected}]);
    gui.fit.Selected = src.Selection;
    gui.info.nXvoxels = 1;
    gui.controls.act_x = 1;
    gui.controls.b_left_y.Enable = 'off';
    gui.controls.b_left_z.Enable = 'off';
    gui.controls.b_right_y.Enable = 'off';
    gui.controls.b_right_z.Enable = 'off';
    if ~strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
        gui.info.nYvoxels = size(MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}).fitParams,3);
        gui.info.nZvoxels = size(MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}).fitParams,1);
    else
        gui.info.nYvoxels = size(MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}),3);
        gui.info.nZvoxels = size(MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}),1);
    end
    % Restore the last position on this sub-tab (clamped to what it contains)
    mem = osp_navMemory(gui, 'recall', ['fit_' gui.fit.Names{gui.fit.Selected}], [1 gui.info.nYvoxels gui.info.nZvoxels]);
    gui.controls.act_y = mem(2);
    gui.controls.act_z = mem(3);
    if ~strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
        if size(MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}).fitParams,3) > 1
            gui.controls.b_left_y.Enable = 'on';
            gui.controls.b_right_y.Enable = 'on';
        end
        if size(MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}).fitParams,1) > 1
            gui.controls.b_left_z.Enable = 'on';
            gui.controls.b_right_z.Enable = 'on';
        end
    else
        % y = sub-spectrum (dim 3), z = basis set (dim 1) of the result
        % array of the selected sub-tab (ref/w/mm have a single spectrum)
        if size(MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}),3) > 1
            gui.controls.b_left_y.Enable = 'on';
            gui.controls.b_right_y.Enable = 'on';
        end
        if size(MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}),1) > 1
            gui.controls.b_left_z.Enable = 'on';
            gui.controls.b_right_z.Enable = 'on';
        end

        % The model-pick slider only makes sense if the selected result
        % contains more than one model
        gui.controls.ModelPick.Value = 1;
        if size(MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}),5) > 1
            gui.controls.ModelPick.Enable = "on";
        else
            gui.controls.ModelPick.Enable = "off";
        end
        
        gui.controls.ModelStep = gui.layout.(gui.layout.fitTabhandles{gui.fit.Selected}).Children(1).Children(4);
        ModelMaxStepValue = MRSCont.fit.results.(gui.fit.Names{gui.fit.Selected}){1,gui.controls.Selected,1,1}.step;
        ModelSliderValues = ModelMaxStepValue - 1;
        if ModelSliderValues == 0
            ModelSliderValues = 1;
        end
        set(gui.controls.ModelStep,'Min', 1, 'Max', ModelMaxStepValue, 'Value', ModelMaxStepValue,'Tooltip', 'Model step', 'SliderStep', [1/(ModelSliderValues),1/(ModelSliderValues)]);
        if ModelMaxStepValue == 1
            set(gui.controls.ModelStep, 'Enable', 'off');
        else
            set(gui.controls.ModelStep, 'Enable', 'on');
        end

    end
%%% 2. UPDATE GUI %%%    
    osp_updateFitWindow(gui);
end