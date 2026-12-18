function osp_syncSubTabs(gui, fromTab)
%% osp_syncSubTabs(gui, fromTab)
%   Keeps the sub-tab selection of the Load, Process and Fit tabs in step
%   when the user leaves one of them: if 'reference' was open on the Load
%   tab, 'ref' is opened on the Process and Fit tabs, and so on.
%
%   Sub-tabs are matched by NAME, not by position. The tabs do not
%   share one ordering (e.g. the Fit tabs follow the field order of
%   MRSCont.fit.results), so the same index can mean different things.
%   If the target tab has no matching sub-tab it is left unchanged.
%
%   USAGE:
%       osp_syncSubTabs(gui, fromTab);
%
%   INPUTS:
%       gui      = OspreyGUI handle object
%       fromTab  = main tab that is being left (1 Load, 2 Process, 3 Fit).
%                  Other values do nothing.

    switch fromTab
        case 1
            key = localKey(localTitle(gui.layout.rawTab, gui.load.Selected));
        case 2
            key = localKey(localTitle(gui.layout.proTab, gui.process.Selected));
        case 3
            key = localKey(localTitle(gui.layout.fitTab, gui.fit.Selected));
        otherwise
            return
    end
    if isempty(key)
        return
    end

    if fromTab ~= 1
        idx = localFind(gui.layout.rawTab, key);
        if ~isempty(idx), gui.load.Selected = idx; end
    end
    if fromTab ~= 2
        idx = localFind(gui.layout.proTab, key);
        if ~isempty(idx), gui.process.Selected = idx; end
    end
    if fromTab ~= 3
        idx = localFind(gui.layout.fitTab, key);
        if ~isempty(idx), gui.fit.Selected = idx; end
    end
end

function t = localTitle(tabPanel, sel)
    titles = tabPanel.TabTitles;
    if isempty(sel) || sel < 1 || sel > numel(titles)
        t = '';
    else
        t = titles{sel};
    end
end

function idx = localFind(tabPanel, key)
    titles = tabPanel.TabTitles;
    keys   = cellfun(@localKey, titles, 'UniformOutput', false);
    idx    = find(strcmp(keys, key), 1);
end

function key = localKey(title)
    % Canonical name shared by the raw ('metabolites', 'MM', 'reference',
    % 'MM reference', 'water'), processed ('metab', 'mm', 'ref', 'mm_ref',
    % 'w') and fit ('metab', 'ref', 'w', 'mm') tab titles.
    s = lower(regexprep(char(title), '[^A-Za-z0-9]', ''));
    switch s
        case {'metabolites', 'metab'}
            key = 'metab';
        case 'mm'
            key = 'mm';
        case {'reference', 'ref'}
            key = 'ref';
        case {'mmreference', 'mmref'}
            key = 'mm_ref';
        case {'water', 'w'}
            key = 'w';
        otherwise
            key = '';
    end
end
