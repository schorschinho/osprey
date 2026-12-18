function [basis, subspectrum, experiment, ModelPick, ModelStep, nExp] = osp_fitIndices(gui, MRSCont)
%% [basis, subspectrum, experiment, ModelPick, ModelStep, nExp] = osp_fitIndices(gui, MRSCont)
%   Returns the indices of the Osprey_gLCM result that is currently shown
%   in the Fit tab, guaranteed to be valid for the selected fit sub-tab.
%
%   The GUI keeps its selections in several independent controls
%   (gui.controls.act_z/act_y/act_x, the model-pick and model-step
%   sliders, the dataset list box). They can get out of sync with the
%   result that is displayed, e.g. a spectrum index > 1 that was set on
%   the 'metab' sub-tab while 'ref', 'w' or 'mm' (one spectrum, one model)
%   is shown. Reading them directly then errors with "Index in position N
%   exceeds array bounds". This function clamps every index to the size
%   of the displayed result and writes corrected values back to the GUI.
%
%   Result layout (Osprey_gLCM):
%       metab{basis, dataset, spectrum, experiment, modelPick}
%       ref / w / mm {1, dataset}
%
%   USAGE:
%       [basis, subspectrum, experiment, ModelPick, ModelStep, nExp] = osp_fitIndices(gui, MRSCont);
%
%   INPUTS:
%       gui      = OspreyGUI handle object
%       MRSCont  = Osprey data container
%
%   OUTPUTS:
%       basis, subspectrum, experiment, ModelPick, ModelStep = valid indices
%       nExp     = number of extra-dimension indices that can be displayed.
%                  For joint (paraIndirect) fits the result is stored at
%                  experiment index 1, and nExp is the number of columns
%                  of the fitted data.

    Style = gui.fit.Names{gui.fit.Selected};
    res   = MRSCont.fit.results.(Style);
    sz    = size(res);
    sz(end+1:5) = 1;

    clampTo = @(v, n) min(max(round(v), 1), max(n, 1));

    dataset     = clampTo(gui.controls.Selected, sz(2));
    basis       = clampTo(gui.controls.act_z,     sz(1));
    subspectrum = clampTo(gui.controls.act_y,     sz(3));
    ModelPick   = clampTo(gui.controls.ModelPick.Value, sz(5));

    obj       = res{basis, dataset, subspectrum, 1, ModelPick};
    ModelStep = clampTo(gui.controls.ModelStep.Value, numel(obj.Model));

    if isfield(obj.Options{1, ModelStep}, 'paraIndirect')
        nExp = size(obj.Data.fids, 2);
    else
        nExp = sz(4);
    end
    experiment = clampTo(gui.controls.act_x, nExp);

    % Write corrected values back so that the controls and labels agree
    % with what is displayed (gui is a handle object).
    if gui.controls.act_z ~= basis,       gui.controls.act_z = basis;       end
    if gui.controls.act_y ~= subspectrum, gui.controls.act_y = subspectrum; end
    if gui.controls.act_x ~= experiment,  gui.controls.act_x = experiment;  end
    if gui.controls.ModelPick.Value ~= ModelPick
        gui.controls.ModelPick.Value = ModelPick;
    end
    if gui.controls.ModelStep.Value ~= ModelStep
        try
            gui.controls.ModelStep.Value = ModelStep;
        catch
            % Slider range not (yet) updated for this tab; the clamped
            % value returned above is still the one that is used.
        end
    end
end
