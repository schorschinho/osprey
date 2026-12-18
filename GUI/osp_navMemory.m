function idx = osp_navMemory(gui, mode, key, limits)
%% idx = osp_navMemory(gui, mode, key, limits)
%   Remembers the navigation indices (extra dimension x, sub-spectrum y,
%   basis z) of a tab so that they are restored when the user comes back
%   to it, instead of being reset to 1.
%
%   USAGE:
%       osp_navMemory(gui, 'save', key);
%       idx = osp_navMemory(gui, 'recall', key, [nX nY nZ]);
%
%   INPUTS:
%       gui     = OspreyGUI handle object
%       mode    = 'save'   stores [act_x act_y act_z] under key
%                 'recall' returns the stored [x y z] ([1 1 1] if none)
%       key     = valid field name, e.g. 'tab2' or 'fit_metab'
%       limits  = (recall only) [nX nY nZ] of the target tab. Remembered
%                 values are clamped to these so that an index that does
%                 not exist in the target (e.g. spectrum 4 on 'ref') can
%                 never be restored.
%
%   NOTE: relies on gui being a handle object (OspreyGUI < handle); the
%   saved memory is written into gui.controls and is lost on a plain struct.

    if ~isfield(gui.controls, 'navMem')
        gui.controls.navMem = struct();
    end
    switch mode
        case 'save'
            gui.controls.navMem.(key) = [gui.controls.act_x gui.controls.act_y gui.controls.act_z];
            idx = [];
        case 'recall'
            if isfield(gui.controls.navMem, key)
                idx = gui.controls.navMem.(key);
            else
                idx = [1 1 1];
            end
            if nargin > 3 && ~isempty(limits)
                idx = min(max(round(idx), 1), max(limits, 1));
            end
        otherwise
            error('osp_navMemory:mode', 'Unknown mode "%s".', mode);
    end
end
