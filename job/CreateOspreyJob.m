classdef CreateOspreyJob < handle
%% CreateOspreyJob
%   Interactive app to create Osprey job files. Every option that can be
%   stored in an Osprey job file is available. Datasets are added one by
%   one with the "+ Add dataset" button (each dataset bundles its MRS and
%   MRI files), in bulk, or by importing a BIDS directory.
%
%   The job is written as a JSON job file (osp_writeJobJSON) and can
%   optionally be exported as a commented .m job script (osp_writeJobM).
%   The job can then be opened in the Osprey GUI or run headless.
%
%   USAGE:
%       CreateOspreyJob                 % start with a new job
%       CreateOspreyJob(jobFile)        % edit an existing .json/.m job
%       CreateOspreyJob(jobSpec)        % start from a job specification
%       app = CreateOspreyJob(...);     % programmatic access, e.g.
%           app.addDataset(ds); app.saveJSON('myJob.json');
%
%   See also osp_jobDefaults, osp_jobValidate, osp_bids2job, OspreyJob.
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)
%
%   HISTORY:
%       2026-11-30: Programmatic re-implementation for Osprey 3.0,
%                   replacing the App Designer version.

    properties (SetAccess = private)
        Job                 % Osprey job specification (see osp_jobDefaults)
        Catalog             % option catalogue (labels, tooltips, items)
        Fig                 % uifigure
        JobFile  = ''       % last saved job file
        Issues              % current validation issues
        Dirty    = false    % unsaved changes
    end

    properties (Access = private)
        UI       = struct   % component handles
        Bindings = struct('path', {}, 'ctrl', {}, 'kind', {})
        Sections = {'Study', 'Datasets', 'Processing', 'Fitting', 'Quantification', 'Output', 'Review'}
        Section  = 'Study'
        Page     = 1
        PageSize = 5
        VisibleRoles        % logical vector over catalog.roles (row 1 = metab)
        LastDir  = pwd
        MPFiles             % available model-procedure files
        Syncing  = false    % true while updating controls from the model
    end

    properties (Constant, Access = private)
        C = struct( ...
            'navy',      [11 71 111]/255, ...
            'navyDark',  [7 45 72]/255, ...
            'navyLight', [33 98 143]/255, ...
            'amber',     [254 186 47]/255, ...
            'bg',        [243 245 248]/255, ...
            'card',      [1 1 1], ...
            'text',      [33 37 41]/255, ...
            'muted',     [108 117 125]/255, ...
            'line',      [222 226 230]/255, ...
            'green',     [40 167 69]/255, ...
            'red',       [210 50 65]/255, ...
            'warn',      [225 135 15]/255, ...
            'chip',      [232 238 245]/255)
    end

    %% ===================================================================
    methods
        function app = CreateOspreyJob(input)
            % Construct the app: load defaults, build the window and show either a
            % new job, a job specification (struct) or an existing job file.
            [app.Job, app.Catalog] = osp_jobDefaults;
            app.VisibleRoles = ismember(app.Catalog.roles(:, 1), {'metab', 'ref', 't1'})';
            app.MPFiles = app.findModelProcedures();
            app.buildUI();
            if nargin >= 1 && ~isempty(input)
                if isstruct(input)
                    app.setJob(input);
                else
                    app.openJob(char(input));
                end
            else
                app.setJob(app.Job);
            end
            app.Dirty = false;
            app.Fig.Visible = 'on';
        end

        function delete(app)
            % Destructor: close the app window together with the object.
            if ~isempty(app.Fig) && isvalid(app.Fig)
                delete(app.Fig);
            end
        end

        %% ---------------- public API --------------------------------
        function setJob(app, job)
            % Replace the current job specification
            defaults = osp_jobDefaults;
            fn = fieldnames(defaults);
            for ii = 1:numel(fn)
                if ~isfield(job, fn{ii})
                    job.(fn{ii}) = defaults.(fn{ii});
                end
            end
            app.Job  = job;
            app.Page = 1;
            for rr = 2:size(app.Catalog.roles, 1)
                role = app.Catalog.roles{rr, 1};
                % show the role if any dataset uses it
                if ~isempty(job.datasets) && any(arrayfun(@(d) ~isempty(d.(role)), job.datasets))
                    app.VisibleRoles(rr) = true;
                end
            end
            app.syncControls();
            app.renderDatasets();
            app.onChanged();
        end

        function job = getJob(app)
            % Return the current job specification (see osp_jobDefaults).
            job = app.Job;
        end

        function setField(app, path, value)
            % Set a (possibly nested, dot-separated) job option
            app.Job = setPath(app.Job, path, value);
            app.afterFieldChange(path);
        end

        function addDataset(app, ds)
            % Append a dataset (default: an empty one)
            if nargin < 2 || isempty(ds)
                ds = osp_jobNewDataset(sprintf('Dataset %d', numel(app.Job.datasets) + 1));
            end
            for ii = 1:numel(ds)
                if isempty(ds(ii).label)
                    ds(ii).label = sprintf('Dataset %d', numel(app.Job.datasets) + 1);
                end
                app.Job.datasets(end+1) = ds(ii);
            end
            app.Page = ceil(numel(app.Job.datasets) / app.PageSize);
            app.updateRoleVisibilityFromData();
            app.renderDatasets();
            app.onChanged();
        end

        function removeDataset(app, k)
            % Remove dataset k and re-render the dataset cards.
            app.Job.datasets(k) = [];
            app.Page = min(app.Page, max(1, ceil(numel(app.Job.datasets) / app.PageSize)));
            app.renderDatasets();
            app.onChanged();
        end

        function duplicateDataset(app, k)
            % Insert a copy of dataset k directly after it.
            ds = app.Job.datasets(k);
            ds.label = [ds.label ' (copy)'];
            app.Job.datasets = [app.Job.datasets(1:k), ds, app.Job.datasets(k+1:end)];
            app.renderDatasets();
            app.onChanged();
        end

        function moveDataset(app, k, direction)
            % Swap dataset k with its neighbour (direction -1 = up, +1 = down).
            j = k + direction;
            if j < 1 || j > numel(app.Job.datasets), return, end
            app.Job.datasets([k j]) = app.Job.datasets([j k]);
            app.renderDatasets();
            app.onChanged();
        end

        function setDatasetFile(app, k, role, value)
            % Set the file of a role ('metab', 'ref', ..., 'seg') of dataset k
            if strcmp(role, 'seg')
                if ischar(value) || isstring(value)
                    value = strtrim(strsplit(char(value), ';'));
                end
                % drop empty entries of the ";"-separated list
                value = value(~cellfun(@isempty, value));
            else
                value = strtrim(char(value));
            end
            app.Job.datasets(k).(role) = value;
            if strcmp(role, 'metab') && startsWith(app.Job.datasets(k).label, 'Dataset ')
                lbl = labelFromPath(value);
                if ~isempty(lbl), app.Job.datasets(k).label = lbl; end
            end
            if strcmp(role, 'mm')
                app.afterFieldChange('datasets.mm');
            end
            app.renderDatasets();
            app.onChanged();
        end

        function setRoleVisible(app, role, tf)
            % Show or hide a file role (e.g. 'mm') on all dataset cards. Hiding a
            % role clears it in all datasets so that the file lists stay consistent.
            rr = find(strcmp(app.Catalog.roles(:, 1), role));
            app.VisibleRoles(rr) = tf;
            if ~tf
                for kk = 1:numel(app.Job.datasets)
                    if strcmp(role, 'seg')
                        app.Job.datasets(kk).seg = {};
                    else
                        app.Job.datasets(kk).(role) = '';
                    end
                end
            end
            if isfield(app.UI, 'roleChecks')
                app.UI.roleChecks(rr - 1).Value = tf;
            end
            app.renderDatasets();
            app.onChanged();
        end

        function n = importBIDS(app, folder, interactive)
            % Import datasets from a BIDS directory. interactive (default
            % true) shows a selection dialog; otherwise all datasets of the
            % first acquisition are imported.
            if nargin < 3, interactive = true; end
            n = 0;
            if nargin < 2 || isempty(folder)
                folder = uigetdir(app.LastDir, 'Select BIDS dataset root');
                app.refocus();
                if isequal(folder, 0), return, end
            end
            app.LastDir = folder;
            dlg = uiprogressdlg(app.Fig, 'Title', 'Import BIDS', 'Message', 'Scanning BIDS directory...', 'Indeterminate', 'on');
            [ds, rep] = osp_bids2job(folder);
            close(dlg);
            if isempty(ds)
                uialert(app.Fig, sprintf('No MRS datasets found in\n%s', folder), 'Import BIDS', 'Icon', 'warning');
                return
            end
            if interactive
                [sel, mode, makeStat] = app.bidsSelectionDialog(ds, rep);
            else
                keys = rep.acqKey;
                sel  = strcmp(keys, keys{1});
                mode = 'replace';
                makeStat = false;
            end
            if ~any(sel) || strcmp(mode, 'cancel'), return, end
            ds  = ds(sel);
            selKeys = rep.datasetKey(sel);
            seq = unique(rep.seqType(sel));
            if strcmp(mode, 'replace')
                app.Job.datasets = ds;
            else
                app.Job.datasets = [app.Job.datasets, ds];
            end
            if numel(seq) > 1 && interactive
                uialert(app.Fig, sprintf(['The selected datasets appear to use different sequences (%s). ' ...
                    'All datasets of one Osprey job must share the same sequence - consider creating one job per sequence.'], ...
                    strjoin(seq, ', ')), 'Mixed sequences', 'Icon', 'warning');
            end
            if numel(seq) == 1 && ~strcmp(seq{1}, app.Job.seqType)
                app.Job.seqType = seq{1};
                app.Job = osp_jobApplySeqDefaults(app.Job);
            elseif strcmp(app.Job.method, 'Osprey_gLCM')
                app.Job = osp_jobApplySeqDefaults(app.Job, 'ModelProcedure');
            end
            if isempty(app.Job.outputFolder)
                app.Job.outputFolder = fullfile(folder, 'derivatives', 'osprey');
            end
            if makeStat && strcmp(mode, 'replace') && ~isempty(rep.participants) && numel(ds) > 1
                % statistics file (not part of BIDS) only on request; re-scan
                % exactly the selected participants and acquisitions
                statFile = fullfile(app.Job.outputFolder, [app.Job.jobName '_stat.csv']);
                keyRe = ['^(' strjoin(cellfun(@(k) regexptranslate('escape', k), unique(selKeys), ...
                    'UniformOutput', false), '|') ')$'];
                [~, rep2] = osp_bids2job(folder, 'participant_label', unique({ds.sub}), 'acq', keyRe, ...
                    'statFile', statFile);
                if ~isempty(rep2.statFile)
                    app.Job.file_stat = rep2.statFile;
                end
            end
            n = numel(ds);
            app.updateRoleVisibilityFromData();
            app.Page = 1;
            app.syncControls();
            app.renderDatasets();
            app.onChanged();
            app.showSection('Datasets');
            app.status(sprintf('Imported %d dataset(s) from %s', n, folder));
        end

        function openJob(app, file)
            % Load an existing .json or .m job file for editing
            if nargin < 2 || isempty(file)
                [f, p] = uigetfile({'*.json;*.m', 'Osprey job files (*.json, *.m)'}, 'Open Osprey job', app.LastDir);
                app.refocus();
                if isequal(f, 0), return, end
                file = fullfile(p, f);
            end
            try
                job = osp_readJobToSpec(file);
            catch err
                uialert(app.Fig, err.message, 'Could not open job');
                return
            end
            app.LastDir = fileparts(file);
            if strcmp(job.method, 'Osprey')
                sel = uiconfirm(app.Fig, ['This job uses the legacy ''Osprey'' fitting method, which is no longer supported ' ...
                    'and cannot be run. Convert the job to Osprey gLCM (with the default model procedures)?'], ...
                    'Legacy fitting method', 'Options', {'Convert to Osprey gLCM', 'Cancel'}, ...
                    'DefaultOption', 1, 'CancelOption', 2, 'Icon', 'warning');
                if ~strcmp(sel, 'Convert to Osprey gLCM'), return, end
                job.method = 'Osprey_gLCM';
                job = osp_jobApplySeqDefaults(job, 'ModelProcedure');
            end
            app.setJob(job);
            if endsWith(file, '.json', 'IgnoreCase', true)
                app.JobFile = file;
            end
            app.Dirty = false;
            app.status(['Opened ' file]);
        end

        function file = saveJSON(app, file)
            % Save the job as a JSON job file. Without a file name, the
            % file is saved as <outputFolder>/<jobName>.json (asks first).
            if nargin < 2 || isempty(file)
                file = app.askSaveFile('.json');
                if isempty(file), return, end
            end
            osp_writeJobJSON(app.Job, file);
            app.JobFile = file;
            app.Dirty   = false;
            app.status(['Saved ' file]);
        end

        function file = exportM(app, file)
            % Export the job as a commented .m job script
            if nargin < 2 || isempty(file)
                file = app.askSaveFile('.m');
                if isempty(file), return, end
            end
            osp_writeJobM(app.Job, file);
            app.status(['Exported ' file]);
        end

        function showSection(app, name)
            % Switch to section NAME (built on first use) and highlight its sidebar
            % button. Opening "Review" refreshes the validation list and JSON preview.
            app.Section = name;
            app.ensureSection(name);
            for ii = 1:numel(app.Sections)
                s = app.Sections{ii};
                isSel = strcmp(s, name);
                if isfield(app.UI.sectionPanels, s)
                    app.UI.sectionPanels.(s).Visible = isSel;
                end
                btn = app.UI.navButtons.(s);
                if isSel
                    btn.BackgroundColor = app.C.card;
                    btn.FontColor = app.C.navy;
                    btn.FontWeight = 'bold';
                else
                    btn.BackgroundColor = app.C.navyDark;
                    btn.FontColor = [1 1 1];
                    btn.FontWeight = 'normal';
                end
            end
            if strcmp(name, 'Review')
                app.updateReview();
            end
            idx = find(strcmp(app.Sections, name));
            app.UI.prevBtn.Enable = idx > 1;
            app.UI.nextBtn.Enable = idx < numel(app.Sections);
        end
    end

    %% ===================================================================
    methods (Access = private)

        %% ---------------- UI construction ----------------------------
        function buildUI(app)
            % Create the window skeleton: header, sidebar, content area and footer.
            % Section pages are created lazily by ensureSection.
            ver = getCurrentVersion;
            app.Fig = uifigure('Name', ['Create Osprey Job - Osprey ' ver.Version], 'Visible', 'off', ...
                'Position', centeredPosition(1240, 800), 'Color', app.C.bg, ...
                'CloseRequestFcn', @(~, ~) app.onClose());
            try %#ok<TRYNC>
                app.Fig.Icon = which('osprey.png');
            end
            root = uigridlayout(app.Fig, [3 1], 'RowHeight', {72, '1x', 60}, ...
                'Padding', 0, 'RowSpacing', 0, 'BackgroundColor', app.C.bg);

            app.buildHeader(root);

            body = uigridlayout(root, [1 2], 'ColumnWidth', {210, '1x'}, 'Padding', 0, ...
                'ColumnSpacing', 0, 'BackgroundColor', app.C.bg);
            body.Layout.Row = 2;
            app.buildSidebar(body);

            content = uigridlayout(body, [1 1], 'Padding', [24 12 24 12], 'BackgroundColor', app.C.bg);
            content.Layout.Column = 2;
            app.UI.content = content;

            % Section pages are built on first use (see ensureSection) to
            % keep the start-up time short.
            app.UI.sectionPanels = struct;
            app.buildFooter(root);
            app.showSection('Study');
        end

        function ensureSection(app, name)
            % Build section NAME if it does not exist yet and sync its controls.
            if isfield(app.UI.sectionPanels, name)
                return
            end
            app.(['build' name])();
            app.syncControls();
            if strcmp(name, 'Datasets')
                app.renderDatasets();
            end
        end

        function buildHeader(app, root)
            % Header bar with logo, title/version and the New/Open/Import BIDS/Help buttons.
            ver = getCurrentVersion;
            hdr = uigridlayout(root, [1 6], 'ColumnWidth', {56, '1x', 90, 110, 130, 70}, ...
                'Padding', [16 10 16 10], 'ColumnSpacing', 10, 'BackgroundColor', app.C.navy);
            hdr.Layout.Row = 1;
            logo = which('osprey.png');
            if ~isempty(logo)
                im = uiimage(hdr, 'ImageSource', logo, 'ScaleMethod', 'fit');
                im.Layout.Column = 1;
            end
            tg = uigridlayout(hdr, [2 1], 'RowHeight', {28, 18}, 'Padding', 0, 'RowSpacing', 0, 'BackgroundColor', app.C.navy);
            tg.Layout.Column = 2;
            uilabel(tg, 'Text', 'Create Osprey Job', 'FontSize', 22, 'FontWeight', 'bold', 'FontColor', [1 1 1]);
            uilabel(tg, 'Text', sprintf('Osprey %s  ·  build a complete, reproducible analysis job', ver.Version), ...
                'FontSize', 12, 'FontColor', [0.78 0.85 0.92]);
            app.headerButton(hdr, 3, 'New', 'Start a new job with default settings', @(~, ~) app.onNew());
            app.headerButton(hdr, 4, 'Open job…', 'Open an existing .json or .m job file', @(~, ~) app.openJob());
            b = app.headerButton(hdr, 5, 'Import BIDS…', 'Create datasets from a BIDS directory', @(~, ~) app.importBIDS());
            b.BackgroundColor = app.C.amber; b.FontColor = app.C.navyDark;
            app.headerButton(hdr, 6, 'Help', 'Open the Osprey documentation on job files', ...
                @(~, ~) web('https://schorschinho.github.io/osprey/the-osprey-job-file.html', '-browser'));
        end

        function b = headerButton(app, parent, col, text, tip, cb)
            % Create one styled header button in column COL.
            b = uibutton(parent, 'Text', text, 'Tooltip', tip, 'ButtonPushedFcn', cb, ...
                'BackgroundColor', app.C.navyLight, 'FontColor', [1 1 1], 'FontWeight', 'bold');
            b.Layout.Column = col;
        end

        function buildSidebar(app, body)
            % Sidebar with one navigation button and status dot per section, plus
            % a colour legend for the status dots.
            n  = numel(app.Sections);
            % rows: spacer, one per section, legend; columns: button, status dot
            sb = uigridlayout(body, [n + 2, 2], 'RowHeight', [{12}, repmat({44}, 1, n), {'1x'}], ...
                'ColumnWidth', {'1x', 22}, 'Padding', [10 8 6 8], 'RowSpacing', 6, 'ColumnSpacing', 2, ...
                'BackgroundColor', app.C.navyDark);
            sb.Layout.Column = 1;
            icons = {'1', '2', '3', '4', '5', '6', '✓'};
            for ii = 1:n
                s = app.Sections{ii};
                b = uibutton(sb, 'Text', sprintf('  %s    %s', icons{ii}, s), 'HorizontalAlignment', 'left', ...
                    'FontSize', 14, 'BackgroundColor', app.C.navyDark, 'FontColor', [1 1 1], ...
                    'ButtonPushedFcn', @(~, ~) app.showSection(s));
                b.Layout.Row = ii + 1; b.Layout.Column = 1;
                app.UI.navButtons.(s) = b;
                d = uilabel(sb, 'Text', '●', 'FontSize', 16, 'FontColor', app.C.muted, 'HorizontalAlignment', 'center');
                d.Layout.Row = ii + 1; d.Layout.Column = 2;
                app.UI.navDots.(s) = d;
            end
            hint = uigridlayout(sb, [4 2], 'RowHeight', {'1x', 16, 16, 16}, 'ColumnWidth', {16, '1x'}, ...
                'Padding', [4 0 0 0], 'RowSpacing', 2, 'ColumnSpacing', 4, 'BackgroundColor', app.C.navyDark);
            hint.Layout.Row = n + 2; hint.Layout.Column = [1 2];
            legend = {[0.35 0.8 0.45], 'ready'; app.C.amber, 'needs attention'; app.C.red, 'error'};
            for ii = 1:3
                l = uilabel(hint, 'Text', '●', 'FontColor', legend{ii, 1}, 'FontSize', 13);
                l.Layout.Row = ii + 1; l.Layout.Column = 1;
                l = uilabel(hint, 'Text', legend{ii, 2}, 'FontColor', [0.7 0.78 0.86], 'FontSize', 11);
                l.Layout.Row = ii + 1; l.Layout.Column = 2;
            end
        end

        function buildFooter(app, root)
            % Footer with status text, Back/Next navigation and the save/run actions.
            ft = uigridlayout(root, [1 8], 'ColumnWidth', {'1x', 90, 90, 110, 110, 100, 150, 120}, ...
                'Padding', [24 12 24 12], 'ColumnSpacing', 10, 'BackgroundColor', app.C.card);
            ft.Layout.Row = 3;
            app.UI.statusLabel = uilabel(ft, 'Text', '', 'FontSize', 13, 'FontColor', app.C.muted);
            app.UI.prevBtn = uibutton(ft, 'Text', '◀  Back', 'ButtonPushedFcn', @(~, ~) app.stepSection(-1));
            app.UI.nextBtn = uibutton(ft, 'Text', 'Next  ▶', 'ButtonPushedFcn', @(~, ~) app.stepSection(1));
            uibutton(ft, 'Text', 'Export .m…', 'Tooltip', 'Export a commented MATLAB job script', ...
                'ButtonPushedFcn', @(~, ~) app.exportM());
            b = uibutton(ft, 'Text', 'Save JSON', 'Tooltip', 'Save the job as a JSON job file', ...
                'FontWeight', 'bold', 'ButtonPushedFcn', @(~, ~) app.onSave(false));
            b.BackgroundColor = app.C.chip;
            uibutton(ft, 'Text', 'Run headless', 'Tooltip', 'Save the job and run the full Osprey pipeline (RunOspreyJob) in the MATLAB command window', ...
                'ButtonPushedFcn', @(~, ~) app.onRunHeadless());
            b = uibutton(ft, 'Text', 'Save & open in Osprey', 'Tooltip', 'Save the job, close this app, and load the job in the Osprey GUI', ...
                'FontWeight', 'bold', 'BackgroundColor', app.C.amber, 'FontColor', app.C.navyDark, ...
                'ButtonPushedFcn', @(~, ~) app.onSave(true));
            b.Layout.Column = 7;
            uibutton(ft, 'Text', 'Close', 'ButtonPushedFcn', @(~, ~) app.onClose());
        end

        function [body, panel] = sectionPage(app, name, subtitle)
            % Create the page for section NAME (title, subtitle, scrollable body).
            % Returns the body grid into which cards are stacked.
            panel = uipanel(app.UI.content, 'BorderType', 'none', 'BackgroundColor', app.C.bg, 'Visible', 'off');
            panel.Layout.Row = 1; panel.Layout.Column = 1;
            g = uigridlayout(panel, [3 1], 'RowHeight', {34, 22, '1x'}, 'Padding', 0, 'RowSpacing', 2, 'BackgroundColor', app.C.bg);
            uilabel(g, 'Text', name, 'FontSize', 24, 'FontWeight', 'bold', 'FontColor', app.C.navy);
            uilabel(g, 'Text', subtitle, 'FontSize', 13, 'FontColor', app.C.muted);
            body = uigridlayout(g, [1 1], 'RowHeight', {'fit'}, 'Padding', [0 10 8 4], ...
                'RowSpacing', 14, 'BackgroundColor', app.C.bg, 'Scrollable', 'on');
            app.UI.sectionPanels.(name) = panel;
        end

        function [g, pnl] = card(app, parent, title, subtitle, nRows, nCols)
            % White card with a title; returns the inner grid
            if nargin < 5, nRows = 1; end
            if nargin < 6, nCols = 2; end
            pnl = uipanel(parent, 'BorderType', 'none', 'BackgroundColor', app.C.card);
            outer = uigridlayout(pnl, [3 1], 'RowHeight', {22, 'fit', 'fit'}, 'Padding', [18 14 18 14], ...
                'RowSpacing', 4, 'BackgroundColor', app.C.card);
            uilabel(outer, 'Text', title, 'FontSize', 15, 'FontWeight', 'bold', 'FontColor', app.C.text);
            if ~isempty(subtitle)
                uilabel(outer, 'Text', subtitle, 'FontSize', 12, 'FontColor', app.C.muted, 'WordWrap', 'on');
            else
                outer.RowHeight{2} = 0;
                uilabel(outer, 'Text', '');
            end
            g = uigridlayout(outer, [nRows nCols], 'RowHeight', repmat({'fit'}, 1, nRows), ...
                'ColumnWidth', [{230}, repmat({'1x'}, 1, nCols - 1)], 'Padding', [0 8 0 0], ...
                'RowSpacing', 10, 'ColumnSpacing', 12, 'BackgroundColor', app.C.card);
        end

        function addCardRow(app, body, pnl)
            % Stack cards vertically inside a scrollable section body
            n = numel(body.Children);
            body.RowHeight = repmat({'fit'}, 1, n);
            pnl.Layout.Row = n;
            pnl.Layout.Column = 1;
            %#ok<*INUSL>
        end

        function lbl = fieldLabel(app, g, row, key, text)
            % Label in column 1 of grid row ROW; text and tooltip from the catalogue
            % entry KEY unless TEXT is given.
            if nargin < 5
                text = app.Catalog.(key).label;
            end
            lbl = uilabel(g, 'Text', text, 'FontColor', app.C.text, 'WordWrap', 'on');
            if isfield(app.Catalog, key)
                lbl.Tooltip = app.Catalog.(key).tooltip;
            end
            lbl.Layout.Row = row; lbl.Layout.Column = 1;
        end

        function tip = tooltipFor(app, key)
            % Tooltip text for catalogue entry KEY ('' if unknown).
            tip = '';
            if isfield(app.Catalog, key), tip = app.Catalog.(key).tooltip; end
        end

        %% ---- bound controls -----------------------------------------
        function c = bindDropdown(app, g, row, path, items, key, labelText)
            % Labelled dropdown bound to job option PATH (dot-separated).
            if nargin < 6, key = strtok(path, '.'); end
            if nargin < 7
                app.fieldLabel(g, row, key);
            else
                app.fieldLabel(g, row, key, labelText);
            end
            c = uidropdown(g, 'Items', items, 'Tooltip', app.tooltipFor(key), ...
                'ValueChangedFcn', @(src, ~) app.onBound(path, src.Value));
            c.Layout.Row = row; c.Layout.Column = 2;
            app.Bindings(end+1) = struct('path', path, 'ctrl', c, 'kind', 'dropdown');
        end

        function c = bindCheck(app, g, row, col, path, text, key)
            % Check box bound to the 0/1 job option PATH.
            if nargin < 7, key = strtok(path, '.'); end
            c = uicheckbox(g, 'Text', text, 'Tooltip', app.tooltipFor(key), ...
                'ValueChangedFcn', @(src, ~) app.onBound(path, double(src.Value)));
            c.Layout.Row = row; c.Layout.Column = col;
            app.Bindings(end+1) = struct('path', path, 'ctrl', c, 'kind', 'check');
        end

        function c = bindNumeric(app, g, row, path, key, labelText)
            % Labelled numeric edit field bound to job option PATH.
            if nargin < 5, key = strtok(path, '.'); end
            if nargin < 6
                app.fieldLabel(g, row, key);
            else
                app.fieldLabel(g, row, key, labelText);
            end
            c = uieditfield(g, 'numeric', 'Tooltip', app.tooltipFor(key), ...
                'ValueChangedFcn', @(src, ~) app.onBound(path, src.Value));
            c.Layout.Row = row; c.Layout.Column = 2;
            app.Bindings(end+1) = struct('path', path, 'ctrl', c, 'kind', 'numeric');
        end

        function c = bindVector(app, g, row, path, key, labelText, placeholder)
            % Text field holding a numeric scalar or vector, e.g. "[0.5 4]"
            if nargin < 7, placeholder = ''; end
            app.fieldLabel(g, row, key, labelText);
            c = uieditfield(g, 'text', 'Tooltip', app.tooltipFor(key), ...
                'ValueChangedFcn', @(src, ~) app.onVector(path, src));
            try c.Placeholder = placeholder; catch, end
            c.Layout.Row = row; c.Layout.Column = 2;
            app.Bindings(end+1) = struct('path', path, 'ctrl', c, 'kind', 'vector');
        end

        function c = bindRange(app, g, row, path, key)
            % Labelled pair of numeric fields bound to a [low high] job option.
            app.fieldLabel(g, row, key);
            rg = uigridlayout(g, [1 3], 'ColumnWidth', {90, 20, 90}, 'Padding', 0, 'ColumnSpacing', 4, 'BackgroundColor', app.C.card);
            rg.Layout.Row = row; rg.Layout.Column = 2;
            lo = uieditfield(rg, 'numeric', 'ValueChangedFcn', @(src, ~) app.onRange(path, 1, src.Value), 'Tooltip', app.tooltipFor(key));
            uilabel(rg, 'Text', '–', 'HorizontalAlignment', 'center');
            hi = uieditfield(rg, 'numeric', 'ValueChangedFcn', @(src, ~) app.onRange(path, 2, src.Value), 'Tooltip', app.tooltipFor(key));
            c = [lo hi];
            app.Bindings(end+1) = struct('path', path, 'ctrl', lo, 'kind', 'range1');
            app.Bindings(end+1) = struct('path', path, 'ctrl', hi, 'kind', 'range2');
        end

        function c = bindPath(app, g, row, path, key, mode, filter)
            % Path edit field with browse buttons (mode: 'file', 'folder', 'both')
            if nargin < 7, filter = {'*.*', 'All files'}; end
            app.fieldLabel(g, row, key);
            nb = 1 + strcmp(mode, 'both');
            pg = uigridlayout(g, [1 1 + nb], 'ColumnWidth', [{'1x'}, repmat({34}, 1, nb)], 'Padding', 0, ...
                'ColumnSpacing', 4, 'BackgroundColor', app.C.card);
            pg.Layout.Row = row; pg.Layout.Column = 2;
            c = uieditfield(pg, 'text', 'Tooltip', app.tooltipFor(key), ...
                'ValueChangedFcn', @(src, ~) app.onBound(path, strtrim(src.Value)));
            if any(strcmp(mode, {'file', 'both'}))
                uibutton(pg, 'Text', '•••', 'FontWeight', 'bold', 'FontColor', app.C.navy,'Tooltip', 'Browse for a file', ...
                    'ButtonPushedFcn', @(~, ~) app.browseInto(c, path, 'file', filter));
            end
            if any(strcmp(mode, {'folder', 'both'}))
                uibutton(pg, 'Text', '📁', 'Tooltip', 'Browse for a folder', ...
                    'ButtonPushedFcn', @(~, ~) app.browseInto(c, path, 'folder', filter));
            end
            app.Bindings(end+1) = struct('path', path, 'ctrl', c, 'kind', 'text');
        end

        function seg = segmented(app, g, row, path, items, labels, key)
            % Segmented control: a row of state buttons
            if nargin < 6 || isempty(labels), labels = items; end
            if nargin < 7, key = strtok(path, '.'); end
            app.fieldLabel(g, row, key);
            sg = uigridlayout(g, [1 numel(items)], 'ColumnWidth', repmat({'1x'}, 1, numel(items)), ...
                'Padding', 0, 'ColumnSpacing', 4, 'BackgroundColor', app.C.card);
            sg.Layout.Row = row; sg.Layout.Column = 2;
            btns = gobjects(1, numel(items));
            for ii = 1:numel(items)
                btns(ii) = uibutton(sg, 'state', 'Text', labels{ii}, 'Tooltip', app.tooltipFor(key), ...
                    'ValueChangedFcn', @(~, ~) app.onSegmented(path, items{ii}));
            end
            seg = struct('buttons', btns, 'items', {items});
            app.Bindings(end+1) = struct('path', path, 'ctrl', sg, 'kind', 'segmented');
            sg.UserData = seg;
        end

        function setSegmentedValue(app, sg, value)
            % Highlight the button of segmented control SG that matches VALUE.
            seg = sg.UserData;
            for ii = 1:numel(seg.items)
                on = strcmp(seg.items{ii}, value);
                seg.buttons(ii).Value = on;
                if on
                    seg.buttons(ii).BackgroundColor = app.C.navy;
                    seg.buttons(ii).FontColor = [1 1 1];
                    seg.buttons(ii).FontWeight = 'bold';
                else
                    seg.buttons(ii).BackgroundColor = app.C.chip;
                    seg.buttons(ii).FontColor = app.C.navy;
                    seg.buttons(ii).FontWeight = 'normal';
                end
            end
        end

        function infoLabel(app, g, row, text, col)
            % Grey, word-wrapped hint text spanning the given grid columns.
            if nargin < 5, col = [1 2]; end
            l = uilabel(g, 'Text', text, 'FontColor', app.C.muted, 'WordWrap', 'on', 'FontSize', 12);
            l.Layout.Row = row; l.Layout.Column = col;
        end

        %% ---- sections -----------------------------------------------
        function buildStudy(app)
            % Study page: sequence type, editing target, localization, data scenario.
            body = app.sectionPage('Study', 'What kind of data are you analyzing?');
            [g, p] = app.card(body, 'Acquisition', 'Sequence type and editing scheme of the metabolite data.', 4, 2);
            app.addCardRow(body, p);
            app.UI.seqSeg = app.segmented(g, 1, 'seqType', app.Catalog.seqType.items, {'Unedited', 'MEGA', 'HERMES', 'HERCULES'});
            app.fieldLabel(g, 2, 'editTarget');
            app.UI.editTarget = uidropdown(g, 'Items', {'none'}, 'Tooltip', app.tooltipFor('editTarget'), ...
                'ValueChangedFcn', @(src, ~) app.onEditTarget(src.Value));
            app.UI.editTarget.Layout.Row = 2; app.UI.editTarget.Layout.Column = 2;
            app.segmented(g, 3, 'MultiVoxel', app.Catalog.MultiVoxel.items, {'Single voxel (SVS)', 'MRSI'});
            app.infoLabel(g, 4, ['Tip: if your data are organized in BIDS format, use "Import BIDS…" in the header to create ' ...
                'all datasets automatically - the sequence type is detected from the file names.']);

            [g, p] = app.card(body, 'Data scenario', '', 2, 2);
            app.addCardRow(body, p);
            app.segmented(g, 1, 'dataScenario', app.Catalog.dataScenario.items, {'In vivo', 'Phantom', 'Series'});
            app.UI.scenarioInfo = uilabel(g, 'Text', '', 'FontColor', app.C.muted, 'WordWrap', 'on', 'FontSize', 12);
            app.UI.scenarioInfo.Layout.Row = 2; app.UI.scenarioInfo.Layout.Column = [1 2];
        end

        function buildDatasets(app)
            % Datasets page: toolbar (add/import/remove, paging), file-type toggles
            % and the scrollable list that renderDatasets fills with dataset cards.
            body = app.sectionPage('Datasets', 'One card per acquisition - add as many as you like.');
            body.Scrollable = 'off';
            body.RowHeight = {'fit', '1x'};
            body.RowSpacing = 8;
            % Toolbar card
            [g, p] = app.card(body, 'Datasets', '', 2, 1);
            p.Layout.Row = 1;
            g.ColumnWidth = {'1x'};
            tb = uigridlayout(g, [1 8], 'ColumnWidth', {140, 120, 120, 100, '1x', 34, 90, 34}, ...
                'Padding', 0, 'ColumnSpacing', 8, 'BackgroundColor', app.C.card);
            tb.Layout.Row = 1;
            uibutton(tb, 'Text', '＋  Add dataset', 'FontWeight', 'bold', 'BackgroundColor', app.C.amber, ...
                'FontColor', app.C.navyDark, 'Tooltip', 'Add an empty dataset card', 'ButtonPushedFcn', @(~, ~) app.addDataset());
            uibutton(tb, 'Text', 'Add multiple…', 'Tooltip', 'Select several metabolite files at once: one dataset per file', ...
                'ButtonPushedFcn', @(~, ~) app.onAddMultiple());
            uibutton(tb, 'Text', 'Import BIDS…', 'Tooltip', 'Create datasets from a BIDS directory', ...
                'ButtonPushedFcn', @(~, ~) app.importBIDS());
            uibutton(tb, 'Text', 'Remove all', 'Tooltip', 'Remove all datasets', 'ButtonPushedFcn', @(~, ~) app.onRemoveAll());
            app.UI.dsCount = uilabel(tb, 'Text', '', 'HorizontalAlignment', 'right', 'FontColor', app.C.muted);
            uibutton(tb, 'Text', '◀', 'Tooltip', 'Previous page', 'ButtonPushedFcn', @(~, ~) app.onPage(-1));
            app.UI.pageLabel = uilabel(tb, 'Text', '', 'HorizontalAlignment', 'center');
            uibutton(tb, 'Text', '▶', 'Tooltip', 'Next page', 'ButtonPushedFcn', @(~, ~) app.onPage(1));

            roles = app.Catalog.roles;
            nOpt  = size(roles, 1) - 1;
            nCol  = ceil(nOpt / 2);
            rg = uigridlayout(g, [2, nCol + 1], 'ColumnWidth', [{110}, repmat({'1x'}, 1, nCol)], 'RowHeight', {20, 20}, ...
                'Padding', 0, 'ColumnSpacing', 14, 'RowSpacing', 4, 'BackgroundColor', app.C.card);
            rg.Layout.Row = 2;
            l = uilabel(rg, 'Text', 'File types:', 'FontWeight', 'bold', 'FontColor', app.C.text, ...
                'Tooltip', 'Choose which files each dataset provides (applies to all datasets).');
            l.Layout.Row = 1; l.Layout.Column = 1;
            checks = gobjects(1, nOpt);
            for rr = 2:size(roles, 1)
                role = roles{rr, 1};
                checks(rr - 1) = uicheckbox(rg, 'Text', roles{rr, 3}, 'Tooltip', roles{rr, 4}, ...
                    'Value', app.VisibleRoles(rr), 'ValueChangedFcn', @(src, ~) app.onRoleToggle(role, src));
                checks(rr - 1).Layout.Row = 1 + (rr - 1 > nCol);
                checks(rr - 1).Layout.Column = 1 + mod(rr - 2, nCol) + 1;
            end
            app.UI.roleChecks = checks;

            % Card list
            list = uigridlayout(body, [1 1], 'RowHeight', {'fit'}, 'Padding', [0 0 6 0], 'RowSpacing', 12, ...
                'BackgroundColor', app.C.bg, 'Scrollable', 'on');
            list.Layout.Row = 2;
            app.UI.dsList = list;
        end

        function buildProcessing(app)
            % Processing page: alignment, eddy-current correction, loading options and
            % MRSI motion correction.
            body = app.sectionPage('Processing', 'Alignment, eddy-current correction and loading options.');
            [g, p] = app.card(body, 'Spectral alignment', '', 5, 2);
            app.addCardRow(body, p);
            app.bindDropdown(g, 1, 'SpecReg', app.Catalog.SpecReg.items);
            app.UI.ssaMets = app.bindDropdown(g, 2, 'SubSpecAlignment.mets', app.Catalog.SubSpecAlignment.items, ...
                'SubSpecAlignment', 'Sub-spectrum alignment (metabolite)');
            app.UI.ssaMM = app.bindDropdown(g, 3, 'SubSpecAlignment.mm', app.Catalog.SubSpecAlignment.items, ...
                'SubSpecAlignment', 'Sub-spectrum alignment (MM)');
            app.UI.unstableWater = app.bindCheck(g, 4, 2, 'UnstableWater', 'Unstable residual water (more robust edited alignment)');
            app.UI.subSpecOrder = app.bindVector(g, 5, 'SubSpecOrder', 'SubSpecOrder', app.Catalog.SubSpecOrder.label, 'automatic, e.g. [2 1 4 3]');

            [g, p] = app.card(body, 'Eddy-current correction', ...
                'Uses the water reference of each dataset. Enter 1 / 0 for all datasets, or one value per dataset, e.g. [1 0 1].', 2, 2);
            app.addCardRow(body, p);
            app.bindVector(g, 1, 'ECCmetab', 'ECCmetab', app.Catalog.ECCmetab.label, '1');
            app.bindVector(g, 2, 'ECCmm', 'ECCmm', app.Catalog.ECCmm.label, '1');

            [g, p] = app.card(body, 'Loading', '', 1, 2);
            app.addCardRow(body, p);
            app.fieldLabel(g, 1, 'undoPhaseCycle');
            app.bindCheck(g, 1, 2, 'undoPhaseCycle', 'Undo phase cycling when loading NIfTI-MRS data');

            [g, p] = app.card(body, 'MRSI motion correction', 'Only used for MRSI data.', 4, 2);
            app.addCardRow(body, p);
            app.UI.mocoCard = p;
            app.bindDropdown(g, 1, 'MoCo.target', app.Catalog.MoCo.items, 'MoCo');
            app.bindNumeric(g, 2, 'MoCo.thresh.thresh', 'MoCo', 'Correlation threshold');
            app.bindNumeric(g, 3, 'MoCo.thresh.ph_thresh', 'MoCo', 'Phase threshold');
            app.bindNumeric(g, 4, 'MoCo.thresh.last_resort_thresh', 'MoCo', 'Last-resort threshold');
        end

        function buildFitting(app)
            % Fitting page: algorithm, gLCM model procedures, basis set/metabolites,
            % LCModel model options (range, baseline, MM, gaps) and LCModel files.
            body = app.sectionPage('Fitting', 'Linear-combination modeling of the processed spectra.');
            [g, p] = app.card(body, 'Algorithm', '', 2, 2);
            app.addCardRow(body, p);
            app.segmented(g, 1, 'method', app.Catalog.method.items, {'Osprey gLCM', 'LCModel'});
            app.UI.methodInfo = uilabel(g, 'Text', '', 'FontColor', app.C.muted, 'WordWrap', 'on', 'FontSize', 12);
            app.UI.methodInfo.Layout.Row = 2; app.UI.methodInfo.Layout.Column = [1 2];

            [g, p] = app.card(body, 'Model procedures (Osprey gLCM)', ...
                'One model-procedure file per spectrum. Defaults are chosen from the sequence type and editing target.', 1, 1);
            app.addCardRow(body, p);
            g.ColumnWidth = {'1x'};
            app.UI.mpCard = p;
            app.UI.mpGrid = uigridlayout(g, [1 3], 'ColumnWidth', {230, '1x', 34}, 'Padding', 0, ...
                'RowSpacing', 8, 'ColumnSpacing', 8, 'BackgroundColor', app.C.card);

            [g, p] = app.card(body, 'Basis set & metabolites', '', 3, 2);
            app.addCardRow(body, p);
            app.bindPath(g, 1, 'basisSet', 'basisSet', 'both', {'*.mat;*.basis;*.BASIS', 'Basis sets (*.mat, *.basis)'});
            app.segmented(g, 2, 'includeMetabsMode', {'default', 'full', 'custom'}, {'Default set', 'Full basis set', 'Custom…'}, 'includeMetabs');
            app.UI.metabGrid = app.buildMetaboliteGrid(g, 3);

            [g, p] = app.card(body, 'Model options', 'Fit range, baseline and macromolecule settings passed to LCModel.', 7, 2);
            app.addCardRow(body, p);
            app.UI.modelCard = p;
            app.bindRange(g, 1, 'range', 'range');
            app.bindRange(g, 2, 'rangeWater', 'rangeWater');
            app.bindNumeric(g, 3, 'bLineKnotSpace');
            app.fieldLabel(g, 4, 'fitMM');
            app.bindCheck(g, 4, 2, 'fitMM', 'Add macromolecule and lipid basis functions');
            app.UI.mm3 = app.bindDropdown(g, 5, 'MM3coModel', app.Catalog.MM3coModel.items);
            app.UI.fwhm = app.bindNumeric(g, 6, 'FWHMMM3co');
            app.fieldLabel(g, 7, 'GAP');
            gg = uigridlayout(g, [1 2], 'ColumnWidth', {'1x', 90}, 'Padding', 0, 'BackgroundColor', app.C.card);
            gg.Layout.Row = 7; gg.Layout.Column = 2;
            app.UI.gapTable = uitable(gg, 'ColumnName', {'Spectrum', 'From [ppm]', 'To [ppm]'}, ...
                'ColumnEditable', true, 'Data', cell(0, 3), 'RowName', {}, ...
                'CellEditCallback', @(~, ~) app.onGapEdit());
            bg = uigridlayout(gg, [3 1], 'RowHeight', {28, 28, '1x'}, 'Padding', 0, 'BackgroundColor', app.C.card);
            uibutton(bg, 'Text', 'Add gap', 'ButtonPushedFcn', @(~, ~) app.onGapAdd());
            uibutton(bg, 'Text', 'Remove', 'ButtonPushedFcn', @(~, ~) app.onGapRemove());
            gg.Parent.RowHeight{7} = 110;

            [g, p] = app.card(body, 'LCModel', '', 2, 2);
            app.addCardRow(body, p);
            app.UI.lcmCard = p;
            app.bindPath(g, 1, 'controlFile', 'controlFile', 'file', {'*.control;*.CONTROL', 'LCModel control files'});
            app.bindPath(g, 2, 'customLCModelBinary', 'customLCModelBinary', 'file', {'*.*', 'LCModel executable'});
        end

        function grid = buildMetaboliteGrid(app, g, row)
            % Empty grid for the custom basis-function check boxes; the check boxes
            % themselves are created on first use by ensureMetabChecks.
            names = [app.Catalog.metabolites, app.Catalog.mm];
            nCol  = 8;
            nRow  = ceil(numel(names) / nCol);
            grid = uigridlayout(g, [nRow nCol], 'RowHeight', repmat({20}, 1, nRow), ...
                'ColumnWidth', repmat({'1x'}, 1, nCol), 'Padding', [0 4 0 0], 'RowSpacing', 2, 'ColumnSpacing', 4, ...
                'BackgroundColor', app.C.card);
            grid.Layout.Row = row; grid.Layout.Column = [1 2];
            grid.UserData = names;
            app.UI.metabChecks = gobjects(1, 0);   % created on first use (see ensureMetabChecks)
        end

        function ensureMetabChecks(app)
            % Create the basis-function check boxes (once) and tick the included ones.
            if ~isempty(app.UI.metabChecks), return, end
            names = app.UI.metabGrid.UserData;
            checks = gobjects(1, numel(names));
            inc = cellstr(app.Job.includeMetabs);
            for ii = 1:numel(names)
                checks(ii) = uicheckbox(app.UI.metabGrid, 'Text', names{ii}, 'FontSize', 11, ...
                    'Value', any(strcmp(names{ii}, inc)), 'ValueChangedFcn', @(~, ~) app.onMetabChecks());
            end
            app.UI.metabChecks = checks;
        end

        function buildQuantification(app)
            % Quantification page: relaxation atlas options and statistics file.
            body = app.sectionPage('Quantification', 'Tissue correction, relaxation and covariates.');
            [g, p] = app.card(body, 'Relaxation', '', 2, 2);
            app.addCardRow(body, p);
            app.fieldLabel(g, 1, 'RelaxationAtlas');
            app.bindCheck(g, 1, 2, 'RelaxationAtlas', 'Use the literature relaxation-time atlas');
            app.fieldLabel(g, 2, 'RelaxationAtlasAge');
            app.bindCheck(g, 2, 2, 'RelaxationAtlasAge', 'Apply age-dependent relaxation correction');

            [g, p] = app.card(body, 'Statistics & covariates', ...
                ['Optional .csv file with one row per dataset (in dataset order). Each column starts with the measure name; ' ...
                 'use a column ''group'' with integers 1..N to define groups for the Overview statistics. ' ...
                 'Can be created from participants.tsv when importing BIDS data (option in the import dialog).'], 1, 2);
            app.addCardRow(body, p);
            app.bindPath(g, 1, 'file_stat', 'file_stat', 'file', {'*.csv', 'CSV files (*.csv)'});
        end

        function buildOutput(app)
            % Output page: job name, output folder, export formats and extra output.
            body = app.sectionPage('Output', 'Where results go and what is exported.');
            [g, p] = app.card(body, 'Job & output folder', '', 2, 2);
            app.addCardRow(body, p);
            app.fieldLabel(g, 1, 'jobName');
            c = uieditfield(g, 'text', 'Tooltip', app.tooltipFor('jobName'), ...
                'ValueChangedFcn', @(src, ~) app.onBound('jobName', strtrim(src.Value)));
            c.Layout.Row = 1; c.Layout.Column = 2;
            app.Bindings(end+1) = struct('path', 'jobName', 'ctrl', c, 'kind', 'text');
            app.bindPath(g, 2, 'outputFolder', 'outputFolder', 'folder');

            [g, p] = app.card(body, 'Export processed spectra', '', 2, 5);
            app.addCardRow(body, p);
            g.ColumnWidth = repmat({'1x'}, 1, 5);
            keys = {'savePDF', 'saveNII', 'saveLCM', 'savejMRUI', 'saveVendor'};
            for ii = 1:numel(keys)
                c = app.bindCheck(g, 1, ii, keys{ii}, app.Catalog.(keys{ii}).label);
                if strcmp(keys{ii}, 'saveLCM'), app.UI.saveLCM = c; end
            end
            app.UI.exportInfo = uilabel(g, 'Text', '', 'FontColor', app.C.muted, 'FontSize', 12, 'WordWrap', 'on');
            app.UI.exportInfo.Layout.Row = 2; app.UI.exportInfo.Layout.Column = [1 5];

            [g, p] = app.card(body, 'Additional output', '', 4, 2);
            app.addCardRow(body, p);
            app.bindPath(g, 1, 'exportParams', 'exportParams', 'folder');
            app.fieldLabel(g, 2, 'deface');
            app.bindCheck(g, 2, 2, 'deface', 'Deface structural images in figures');
            app.bindNumeric(g, 3, 'cosmetics.LB', 'cosmetics', 'Figure line broadening [Hz]');
            app.bindNumeric(g, 4, 'cosmetics.Zoom', 'cosmetics', 'Figure zoom');
        end

        function buildReview(app)
            % Review page: validation table and read-only JSON preview.
            body = app.sectionPage('Review', 'Check the job and save it.');
            body.Scrollable = 'off';
            body.RowHeight = {'fit', '1x'};
            [g, p] = app.card(body, 'Validation', 'Click a row to jump to the section.', 1, 1);
            p.Layout.Row = 1;
            g.ColumnWidth = {'1x'};
            app.UI.issueTable = uitable(g, 'ColumnName', {'', 'Section', 'Message'}, 'RowName', {}, ...
                'ColumnWidth', {30, 120, 'auto'}, 'Data', cell(0, 3), ...
                'CellSelectionCallback', @(src, evt) app.onIssueClick(evt));
            g.RowHeight = {150};
            [g, p] = app.card(body, 'JSON preview', 'This is exactly what will be written to the job file.', 1, 1);
            p.Layout.Row = 2;
            g.ColumnWidth = {'1x'};
            g.RowHeight = {'1x'};
            p.Children(1).RowHeight{3} = '1x';
            app.UI.jsonPreview = uitextarea(g, 'Editable', 'off', 'FontName', 'Consolas', 'FontSize', 12);
        end

        %% ---------------- dataset cards -----------------------------
        function renderDatasets(app)
            % Rebuild the cards of the current page of datasets plus the "+" card.
            if ~isfield(app.UI, 'dsList'), return, end
            list = app.UI.dsList;
            delete(list.Children);
            ds  = app.Job.datasets;
            nDs = numel(ds);
            nPages = max(1, ceil(nDs / app.PageSize));
            app.Page = min(max(1, app.Page), nPages);
            idx = (app.Page - 1) * app.PageSize + 1 : min(nDs, app.Page * app.PageSize);
            app.UI.pageLabel.Text = sprintf('%d / %d', app.Page, nPages);
            app.UI.dsCount.Text = sprintf('%d dataset(s)', nDs);
            roles = app.Catalog.roles(app.VisibleRoles, :);
            nCards = numel(idx) + 1;
            list.RowHeight = repmat({'fit'}, 1, nCards);
            for cc = 1:numel(idx)
                app.datasetCard(list, cc, idx(cc), roles);
            end
            % "+" card
            plus = uibutton(list, 'Text', '＋   Add dataset', 'FontSize', 16, 'FontWeight', 'bold', ...
                'BackgroundColor', app.C.chip, 'FontColor', app.C.navy, ...
                'Tooltip', 'Add another dataset (metabolite data plus optional reference, water, MM and structural files)', ...
                'ButtonPushedFcn', @(~, ~) app.addDataset());
            plus.Layout.Row = nCards;
            list.RowHeight{nCards} = 56;
        end

        function datasetCard(app, list, row, k, roles)
            % Create the card of dataset K: header (label, status, actions) and one
            % row per visible file role with path field, status and browse buttons.
            d = app.Job.datasets(k);
            pnl = uipanel(list, 'BorderType', 'none', 'BackgroundColor', app.C.card);
            pnl.Layout.Row = row;
            nR  = size(roles, 1);
            g = uigridlayout(pnl, [nR + 1, 1], 'RowHeight', [{30}, repmat({26}, 1, nR)], 'Padding', [14 10 14 12], ...
                'RowSpacing', 6, 'BackgroundColor', app.C.card);
            % header
            h = uigridlayout(g, [1 7], 'ColumnWidth', {44, '1x', 105, 30, 30, 30, 30}, 'Padding', 0, ...
                'ColumnSpacing', 6, 'BackgroundColor', app.C.card);
            uilabel(h, 'Text', sprintf('#%d', k), 'FontSize', 15, 'FontWeight', 'bold', 'FontColor', app.C.navy);
            uieditfield(h, 'text', 'Value', d.label, 'FontWeight', 'bold', 'Tooltip', 'Dataset label (for display only)', ...
                'ValueChangedFcn', @(src, ~) app.onDatasetLabel(k, src.Value));
            % ready = every visible role is filled and its file(s) exist
            ok = all(cellfun(@(r) ~isempty(d.(r)) && app.roleOk(d, r), roles(:, 1)));
            uilabel(h, 'Text', ternary(ok, '✓ ready', '⚠ incomplete'), 'FontColor', ternary(ok, app.C.green, app.C.warn), ...
                'FontWeight', 'bold', 'HorizontalAlignment', 'right');
            uibutton(h, 'Text', '⧉', 'Tooltip', 'Duplicate dataset', 'ButtonPushedFcn', @(~, ~) app.duplicateDataset(k));
            uibutton(h, 'Text', '▲', 'Tooltip', 'Move up', 'ButtonPushedFcn', @(~, ~) app.moveDataset(k, -1));
            uibutton(h, 'Text', '▼', 'Tooltip', 'Move down', 'ButtonPushedFcn', @(~, ~) app.moveDataset(k, 1));
            uibutton(h, 'Text', '✕', 'Tooltip', 'Remove dataset', 'FontColor', app.C.red, ...
                'ButtonPushedFcn', @(~, ~) app.removeDataset(k));
            % file rows
            for rr = 1:nR
                role = roles{rr, 1};
                r = uigridlayout(g, [1 5], 'ColumnWidth', {170, '1x', 22, 34, 34}, 'Padding', 0, ...
                    'ColumnSpacing', 6, 'BackgroundColor', app.C.card);
                lbl = roles{rr, 3};
                if strcmp(role, 'metab'), lbl = [lbl ' *']; end
                uilabel(r, 'Text', lbl, 'Tooltip', roles{rr, 4}, 'FontColor', app.C.text);
                val = d.(role);
                if strcmp(role, 'seg'), val = strjoin(cellstr(val), '; '); end
                ef = uieditfield(r, 'text', 'Value', val, 'Tooltip', roles{rr, 4}, ...
                    'ValueChangedFcn', @(src, ~) app.setDatasetFile(k, role, src.Value));
                try ef.Placeholder = ternary(strcmp(role, 'seg'), 'GM; WM; CSF  or a single 4D file', 'path to file or folder'); catch, end
                [sym, col] = app.fileStatus(d.(role));
                uilabel(r, 'Text', sym, 'FontColor', col, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
                uibutton(r, 'Text', '•••', 'FontWeight', 'bold', 'FontColor', app.C.navy,'Tooltip', 'Browse for file(s)', ...
                    'ButtonPushedFcn', @(~, ~) app.browseDatasetFile(k, role, 'file'));
                if roles{rr, 5}
                    uibutton(r, 'Text', '📁', 'Tooltip', 'Browse for a folder (DICOM/RDA series, GE DICOM T1)', ...
                        'ButtonPushedFcn', @(~, ~) app.browseDatasetFile(k, role, 'folder'));
                end
            end
        end

        function tf = roleOk(app, d, role)
            % True if the file(s) of ROLE in dataset D exist (empty counts as OK).
            v = d.(role);
            if isempty(v)
                tf = true;  % empty optional roles are checked globally
                return
            end
            v = cellstr(v);
            % all given files/folders exist
            tf = all(cellfun(@(x) isfile(x) || isfolder(x), v));
        end

        function [sym, col] = fileStatus(app, v)
            % Status symbol and colour for a path value: '' (empty), check or cross.
            if isempty(v)
                sym = ''; col = app.C.muted;
                return
            end
            v = cellstr(v);
            % all given files/folders exist
            if all(cellfun(@(x) isfile(x) || isfolder(x), v))
                sym = '✓'; col = app.C.green;
            else
                sym = '✗'; col = app.C.red;
            end
        end

        %% ---------------- model procedures --------------------------
        function files = findModelProcedures(~)
            % All gLCM model-procedure JSON files shipped with Osprey, defaults first.
            [~, root] = osp_jobModelProcedureFolder();
            d = dir(fullfile(root, '**', '*.json'));
            files = fullfile({d.folder}, {d.name});
            % defaults first
            isDef = contains(files, [filesep 'defaults' filesep]);
            files = [files(isDef), files(~isDef)];
        end

        function renderModelProcedures(app)
            % Rebuild the model-procedure rows (one per spectrum plus ref/w/mm),
            % each with a dropdown of shipped files and a browse button.
            if ~isfield(app.UI, 'mpGrid'), return, end
            g = app.UI.mpGrid;
            delete(g.Children);
            mp = app.Job.ModelProcedure;
            % does any dataset have metabolite-nulled data?
            hasMM = ~isempty(app.Job.datasets) && any(arrayfun(@(d) ~isempty(d.mm), app.Job.datasets));
            [~, labels] = osp_jobDefaultModelProcedure(app.Job.seqType, app.Job.editTarget, hasMM);
            rows = {};
            for ii = 1:max(numel(mp.metab), numel(labels))
                if ii <= numel(labels), l = labels{ii}; else, l = sprintf('spectrum %d', ii); end
                rows(end+1, :) = {'metab', ii, ['Metabolite: ' l]}; %#ok<AGROW>
            end
            rows(end+1, :) = {'ref', 1, 'Water reference'};
            rows(end+1, :) = {'w', 1, 'Short-TE water'};
            if hasMM || ~isempty(mp.mm)
                rows(end+1, :) = {'mm', 1, 'Metabolite-nulled (MM)'};
            end
            n = size(rows, 1);
            g.RowHeight = [repmat({26}, 1, n), {28}];
            [~, root] = osp_jobModelProcedureFolder();
            names = strrep(app.MPFiles, [root filesep], '');
            for ii = 1:n
                fld = rows{ii, 1}; pos = rows{ii, 2};
                cur = '';
                if numel(mp.(fld)) >= pos, cur = mp.(fld){pos}; end
                l = uilabel(g, 'Text', rows{ii, 3}, 'FontColor', app.C.text);
                l.Layout.Row = ii; l.Layout.Column = 1;
                items = [{'(none)'}, names];
                data  = [{''}, app.MPFiles];
                if ~isempty(cur) && ~any(strcmp(data, cur))
                    [~, nm, ex] = fileparts(cur);
                    items{end+1} = ['custom: ' nm ex]; %#ok<AGROW>
                    data{end+1}  = cur; %#ok<AGROW>
                end
                dd = uidropdown(g, 'Items', items, 'ItemsData', data, 'Value', cur, 'Tooltip', cur, ...
                    'ValueChangedFcn', @(src, ~) app.onModelProcedure(fld, pos, src.Value));
                dd.Layout.Row = ii; dd.Layout.Column = 2;
                b = uibutton(g, 'Text', '•••', 'FontWeight', 'bold', 'FontColor', app.C.navy,'Tooltip', 'Browse for a model-procedure JSON file', ...
                    'ButtonPushedFcn', @(~, ~) app.browseModelProcedure(fld, pos));
                b.Layout.Row = ii; b.Layout.Column = 3;
            end
            b = uibutton(g, 'Text', 'Reset to defaults', 'ButtonPushedFcn', @(~, ~) app.onResetModelProcedures());
            b.Layout.Row = n + 1; b.Layout.Column = 2;
            b.HorizontalAlignment = 'center';
        end

        %% ---------------- sync model -> controls --------------------
        function syncControls(app)
            % Copy all values from app.Job into the bound controls (model -> view).
            % Callbacks are suppressed while syncing (app.Syncing).
            app.Syncing = true;
            cleaner = onCleanup(@() app.endSync());
            for ii = 1:numel(app.Bindings)
                b = app.Bindings(ii);
                if strcmp(b.path, 'includeMetabsMode')
                    val = includeMode(app.Job.includeMetabs);
                else
                    val = getPath(app.Job, b.path);
                end
                switch b.kind
                    case 'dropdown'
                        if ~any(strcmp(b.ctrl.Items, val))
                            b.ctrl.Items = [b.ctrl.Items, {val}];
                        end
                        b.ctrl.Value = val;
                    case 'check'
                        b.ctrl.Value = logical(val);
                    case 'numeric'
                        b.ctrl.Value = double(val);
                    case 'vector'
                        if isempty(val), b.ctrl.Value = ''; else, b.ctrl.Value = vec2str(val); end
                        b.ctrl.BackgroundColor = [1 1 1];
                    case 'range1'
                        b.ctrl.Value = val(1);
                    case 'range2'
                        b.ctrl.Value = val(2);
                    case 'text'
                        b.ctrl.Value = char(val);
                    case 'segmented'
                        app.setSegmentedValue(b.ctrl, val);
                end
            end
            if isfield(app.UI, 'metabChecks')
                % metabolite checkboxes
                inc = cellstr(app.Job.includeMetabs);
                for ii = 1:numel(app.UI.metabChecks)
                    app.UI.metabChecks(ii).Value = any(strcmp(app.UI.metabChecks(ii).Text, inc));
                end
                % GAP table
                gf = fieldnames(app.Job.GAP);
                data = cell(numel(gf), 3);
                for ii = 1:numel(gf)
                    v = app.Job.GAP.(gf{ii});
                    data(ii, :) = {gf{ii}, v(1), v(min(2, end))};
                end
                app.UI.gapTable.Data = data;
            end
            app.syncEditTarget();
            app.renderModelProcedures();
            app.updateDependent();
        end

        function endSync(app)
            % Clear the syncing flag (used by onCleanup in syncControls).
            app.Syncing = false;
        end

        function syncEditTarget(app)
            % Fill the editing-target dropdown with the choices of the sequence type.
            items = app.Catalog.editTargetItems.(app.Job.seqType);
            val   = strjoin(cellstr(app.Job.editTarget), ', ');
            if ~any(strcmp(items, val))
                items = [items, {val}];
            end
            app.UI.editTarget.Items = items;
            app.UI.editTarget.Value = val;
            app.UI.editTarget.Enable = ~strcmp(app.Job.seqType, 'unedited');
        end

        function updateDependent(app)
            % Enable/disable and show/hide controls that depend on other
            % options. Only touches sections that have been built.
            job = app.Job;
            isEdited = ~strcmp(job.seqType, 'unedited');
            isGLCM   = strcmp(job.method, 'Osprey_gLCM');
            isLCM    = strcmp(job.method, 'LCModel');
            ui = app.UI;
            if isfield(ui, 'ssaMets')            % Processing
                editedOnly = {ui.ssaMets, ui.ssaMM, ui.unstableWater, ui.subSpecOrder};
                for ii = 1:numel(editedOnly)
                    editedOnly{ii}.Enable = isEdited;
                end
                ui.mocoCard.Visible = strcmp(job.MultiVoxel, 'MRSI');
                collapseHidden(ui.mocoCard);
            end
            if isfield(ui, 'mpCard')             % Fitting
                ui.mm3.Enable  = isEdited;
                ui.fwhm.Enable = isEdited && ~strcmp(job.MM3coModel, 'none');
                ui.mpCard.Visible    = isGLCM;
                ui.lcmCard.Visible   = isLCM;
                ui.modelCard.Visible = isLCM;
                collapseHidden(ui.mpCard); collapseHidden(ui.lcmCard); collapseHidden(ui.modelCard);
                isCustom = strcmp(includeMode(job.includeMetabs), 'custom');
                ui.metabGrid.Visible = isCustom;
                if isCustom
                    app.ensureMetabChecks();
                end
                ui.metabGrid.Parent.RowHeight{3} = ternary(isCustom, 'fit', 0);
                switch job.method
                    case 'Osprey_gLCM'
                        ui.methodInfo.Text = ['Generalized linear-combination modeling (default). Please cite: Zöllner HJ et al., ' ...
                            'Simultaneous multi-transient linear-combination modeling of MRS data improves uncertainty estimation. MRM 2024;92:916-925.'];
                    case 'LCModel'
                        ui.methodInfo.Text = 'Runs the bundled (or a custom) LCModel binary. LCModel .RAW export is enabled automatically. A basis set file is required.';
                end
            end
            if isfield(ui, 'saveLCM')            % Output
                ui.saveLCM.Enable = ~isLCM;
                if isLCM
                    ui.saveLCM.Value = true;
                    ui.exportInfo.Text = 'LCModel export is always enabled when fitting with LCModel.';
                else
                    ui.saveLCM.Value = logical(job.saveLCM);
                    ui.exportInfo.Text = '';
                end
            end
            if isfield(ui, 'scenarioInfo')       % Study
                switch job.dataScenario
                    case 'phantom'
                        ui.scenarioInfo.Text = 'Phantom data: Osprey uses a baseline knot spacing of 1 ppm and no MM/lipid basis functions.';
                    case 'Series'
                        ui.scenarioInfo.Text = 'Series data (e.g. TE series) are modeled jointly along the extra dimension with Osprey gLCM - choose a matching model procedure (e.g. TE_Series/...).';
                    otherwise
                        ui.scenarioInfo.Text = 'Standard in-vivo data.';
                end
            end
        end

        %% ---------------- change handling ---------------------------
        function onBound(app, path, value)
            % Callback of all bound controls: store VALUE at PATH. The pseudo path
            % 'includeMetabsMode' maps the default/full/custom choice to includeMetabs.
            if app.Syncing, return, end
            if strcmp(path, 'includeMetabsMode')
                switch value
                    case 'custom'
                        if ~strcmp(includeMode(app.Job.includeMetabs), 'custom')
                            app.Job.includeMetabs = {'NAA', 'Cr', 'PCh', 'GPC', 'mI', 'Glu', 'Gln', 'GABA', 'GSH', 'Lac'};
                        end
                    otherwise
                        app.Job.includeMetabs = {value};
                end
                app.syncControls();
                app.onChanged();
                return
            end
            app.setField(path, value);
        end

        function onSegmented(app, path, value)
            % Callback of segmented controls: store the value and re-highlight so the
            % buttons behave like a radio group.
            if app.Syncing, return, end
            % make it behave like a radio group
            app.onBound(path, value);
            for ii = 1:numel(app.Bindings)
                if strcmp(app.Bindings(ii).path, path) && strcmp(app.Bindings(ii).kind, 'segmented')
                    if strcmp(path, 'includeMetabsMode')
                        app.setSegmentedValue(app.Bindings(ii).ctrl, includeMode(app.Job.includeMetabs));
                    else
                        app.setSegmentedValue(app.Bindings(ii).ctrl, getPath(app.Job, path));
                    end
                end
            end
        end

        function afterFieldChange(app, path)
            % Apply side effects of a changed option (e.g. sequence defaults after a
            % seqType change), then re-validate.
            switch path
                case 'seqType'
                    app.Job = osp_jobApplySeqDefaults(app.Job);
                    app.syncControls();
                    app.status('Editing target, MM3 model and model procedures were set to the defaults for this sequence type.');
                case 'datasets.mm'
                    if strcmp(app.Job.method, 'Osprey_gLCM')
                        app.Job = osp_jobApplySeqDefaults(app.Job, 'ModelProcedure');
                        app.renderModelProcedures();
                    end
                case 'method'
                    if strcmp(app.Job.method, 'Osprey_gLCM') && isempty(app.Job.ModelProcedure.metab)
                        app.Job = osp_jobApplySeqDefaults(app.Job, 'ModelProcedure');
                    end
                    app.renderModelProcedures();
                    app.updateDependent();
                otherwise
                    app.updateDependent();
            end
            app.onChanged();
        end

        function onChanged(app)
            % Re-validate the job and update the sidebar dots, footer status and (if
            % visible) the Review page.
            app.Dirty = true;
            app.Issues = osp_jobValidate(app.Job);
            sev = {app.Issues.severity};
            sec = {app.Issues.section};
            for ii = 1:numel(app.Sections)
                s = app.Sections{ii};
                if strcmp(s, 'Review')
                    m = true(size(sev));
                else
                    m = strcmp(sec, s);
                end
                if any(strcmp(sev(m), 'error'))
                    col = app.C.red;
                elseif any(strcmp(sev(m), 'warning'))
                    col = app.C.amber;
                else
                    col = [0.35 0.8 0.45];
                end
                app.UI.navDots.(s).FontColor = col;
            end
            nE = sum(strcmp(sev, 'error')); nW = sum(strcmp(sev, 'warning'));
            nDs = numel(app.Job.datasets);
            if nE == 0
                txt = sprintf('✓  Ready  ·  %d dataset(s)  ·  %s  ·  %s', nDs, app.Job.seqType, app.Job.method);
                if nW > 0, txt = [txt sprintf('  ·  %d warning(s)', nW)]; end
                app.UI.statusLabel.FontColor = app.C.green;
            else
                txt = sprintf('✗  %d error(s), %d warning(s)  -  see Review', nE, nW);
                app.UI.statusLabel.FontColor = app.C.red;
            end
            app.UI.statusLabel.Text = txt;
            if strcmp(app.Section, 'Review')
                app.updateReview();
            end
        end

        function updateReview(app)
            % Fill the validation table (coloured by severity) and the JSON preview.
            if ~isfield(app.UI, 'issueTable'), return, end
            iss = app.Issues;
            sym = struct('error', '✗', 'warning', '⚠', 'info', 'ℹ');
            data = cell(numel(iss), 3);
            for ii = 1:numel(iss)
                data(ii, :) = {sym.(iss(ii).severity), iss(ii).section, iss(ii).message};
            end
            t = app.UI.issueTable;
            removeStyle(t);
            if isempty(iss)
                t.Data = {'✓', 'All', 'No problems found. The job is ready to be saved.'};
                addStyle(t, uistyle('FontColor', app.C.green), 'row', 1);
            else
                t.Data = data;
                cols = struct('error', app.C.red, 'warning', app.C.warn, 'info', app.C.muted);
                for ii = 1:numel(iss)
                    addStyle(t, uistyle('FontColor', cols.(iss(ii).severity)), 'row', ii);
                end
            end
            try
                app.UI.jsonPreview.Value = splitlines(osp_writeJobJSON(app.Job));
            catch err
                app.UI.jsonPreview.Value = {['Could not create JSON: ' err.message]};
            end
        end

        function onVector(app, path, src)
            % Parse a numeric scalar/vector typed as text (e.g. "[1 0 1]"); invalid
            % input turns the field red and is not stored.
            str = strtrim(src.Value);
            if isempty(str)
                val = [];
            else
                val = str2num(str); %#ok<ST2NM>
            end
            if isempty(val) && ~isempty(str)
                src.BackgroundColor = [1 0.9 0.9];
                return
            end
            src.BackgroundColor = [1 1 1];
            if isempty(val) && ~strcmp(path, 'SubSpecOrder')
                val = 1;
                src.Value = '1';
            end
            app.setField(path, val);
        end

        function onRange(app, path, idx, value)
            % Update element IDX (1 = low, 2 = high) of the range option PATH.
            v = getPath(app.Job, path);
            v(idx) = value;
            app.setField(path, v);
        end

        function onEditTarget(app, value)
            % Store the editing target(s) ("GABA, GSH" -> {'GABA','GSH'}) and update
            % the default model procedures.
            app.Job.editTarget = strtrim(strsplit(value, ','));
            if strcmp(app.Job.method, 'Osprey_gLCM')
                app.Job = osp_jobApplySeqDefaults(app.Job, 'ModelProcedure');
                app.renderModelProcedures();
            end
            app.onChanged();
        end

        function onMetabChecks(app)
            % Store the ticked basis functions as the custom includeMetabs list.
            sel = app.UI.metabChecks([app.UI.metabChecks.Value]);
            app.Job.includeMetabs = {sel.Text};
            if isempty(app.Job.includeMetabs)
                app.Job.includeMetabs = {''};
            end
            app.onChanged();
        end

        function onModelProcedure(app, fld, pos, value)
            % Set (or clear, if VALUE is empty) model procedure POS of type FLD.
            mp = app.Job.ModelProcedure;
            if isempty(value)
                if pos <= numel(mp.(fld)), mp.(fld)(pos) = []; end
            else
                mp.(fld){pos} = value;
            end
            app.Job.ModelProcedure = mp;
            app.renderModelProcedures();
            app.onChanged();
        end

        function browseModelProcedure(app, fld, pos)
            % Pick a model-procedure JSON file for entry POS of type FLD.
            folder = osp_jobModelProcedureFolder();
            [f, p] = uigetfile('*.json', 'Select model procedure', folder);
            app.refocus();
            if isequal(f, 0), return, end
            app.onModelProcedure(fld, pos, fullfile(p, f));
        end

        function onResetModelProcedures(app)
            % Reset all model procedures to the defaults for the current sequence.
            app.Job = osp_jobApplySeqDefaults(app.Job, 'ModelProcedure');
            app.renderModelProcedures();
            app.onChanged();
        end

        function onGapEdit(app)
            % Convert the GAP table rows {spectrum, from, to} into job.GAP.
            data = app.UI.gapTable.Data;
            gap = struct();
            for ii = 1:size(data, 1)
                name = matlab.lang.makeValidName(char(string(data{ii, 1})));
                lo = toDouble(data{ii, 2}); hi = toDouble(data{ii, 3});
                if ~isempty(name) && ~isnan(lo) && ~isnan(hi)
                    gap.(name) = [lo hi];
                end
            end
            app.Job.GAP = gap;
            app.onChanged();
        end

        function onGapAdd(app)
            % Append a new fit-range gap row with example values.
            app.UI.gapTable.Data(end+1, :) = {'A', 1.95, 2.05};
            app.onGapEdit();
        end

        function onGapRemove(app)
            % Remove the last fit-range gap row.
            if ~isempty(app.UI.gapTable.Data)
                app.UI.gapTable.Data(end, :) = [];
                app.onGapEdit();
            end
        end

        function onDatasetLabel(app, k, value)
            % Store the display label of dataset K.
            app.Job.datasets(k).label = value;
            app.Dirty = true;
        end

        function onRoleToggle(app, role, src)
            % Callback of the file-type check boxes; asks before removing data.
            if ~src.Value
                % is this role used by any dataset?
                has = ~isempty(app.Job.datasets) && any(arrayfun(@(d) ~isempty(d.(role)), app.Job.datasets));
                if has
                    sel = uiconfirm(app.Fig, 'Hiding this file type removes it from all datasets. Continue?', ...
                        'Remove file type', 'Options', {'Remove', 'Cancel'}, 'DefaultOption', 2, 'CancelOption', 2);
                    if ~strcmp(sel, 'Remove')
                        src.Value = true;
                        return
                    end
                end
            end
            app.setRoleVisible(role, src.Value);
            if strcmp(role, 'mm'), app.afterFieldChange('datasets.mm'); end
        end

        function updateRoleVisibilityFromData(app)
            % Show every file role that is used by at least one dataset.
            for rr = 2:size(app.Catalog.roles, 1)
                role = app.Catalog.roles{rr, 1};
                % is this role used by any dataset?
                if ~isempty(app.Job.datasets) && any(arrayfun(@(d) ~isempty(d.(role)), app.Job.datasets))
                    app.VisibleRoles(rr) = true;
                end
                if isfield(app.UI, 'roleChecks')
                    app.UI.roleChecks(rr - 1).Value = app.VisibleRoles(rr);
                end
            end
        end

        function onAddMultiple(app)
            % Select several metabolite files and add one dataset per file.
            [f, p] = uigetfile({'*.*', 'MRS data (all files)'}, 'Select metabolite data (one dataset per file)', ...
                app.LastDir, 'MultiSelect', 'on');
            app.refocus();
            if isequal(f, 0), return, end
            f = cellstr(f);
            app.LastDir = p;
            ds = osp_jobNewDataset();
            ds(1) = [];
            for ii = 1:numel(f)
                d = osp_jobNewDataset(labelFromPath(fullfile(p, f{ii})));
                d.metab = fullfile(p, f{ii});
                ds(end+1) = d; %#ok<AGROW>
            end
            app.addDataset(ds);
        end

        function onRemoveAll(app)
            % Remove all datasets after confirmation.
            if isempty(app.Job.datasets), return, end
            sel = uiconfirm(app.Fig, sprintf('Remove all %d datasets?', numel(app.Job.datasets)), 'Remove all', ...
                'Options', {'Remove all', 'Cancel'}, 'DefaultOption', 2, 'CancelOption', 2);
            if strcmp(sel, 'Remove all')
                app.Job.datasets(:) = [];
                app.renderDatasets();
                app.onChanged();
            end
        end

        function onPage(app, step)
            % Go STEP pages forward/backward in the dataset list.
            app.Page = app.Page + step;
            app.renderDatasets();
        end

        function stepSection(app, step)
            % Go to the previous (-1) or next (+1) section.
            idx = find(strcmp(app.Sections, app.Section)) + step;
            idx = min(max(idx, 1), numel(app.Sections));
            app.showSection(app.Sections{idx});
        end

        function onIssueClick(app, evt)
            % Jump to the section of the clicked validation issue.
            if isempty(evt.Indices), return, end
            row = evt.Indices(1, 1);
            if row <= numel(app.Issues)
                app.showSection(app.Issues(row).section);
            end
        end

        %% ---------------- file dialogs ------------------------------
        function browseInto(app, ctrl, path, mode, filter)
            % Browse for a file or folder and store it in edit field CTRL and option PATH.
            start = app.LastDir;
            if strcmp(mode, 'folder')
                p = uigetdir(start, 'Select folder');
                app.refocus();
                if isequal(p, 0), return, end
                value = p;
            else
                [f, p] = uigetfile(filter, 'Select file', start);
                app.refocus();
                if isequal(f, 0), return, end
                value = fullfile(p, f);
            end
            app.LastDir = p;
            ctrl.Value = value;
            app.onBound(path, value);
        end

        function browseDatasetFile(app, k, role, mode)
            % Browse for the file(s) or folder of ROLE in dataset K (segmentation
            % allows selecting several files).
            start = app.LastDir;
            cur = app.Job.datasets(k).(role);
            if ~isempty(cur) && ischar(cur)
                start = fileparts(cur);
            end
            if strcmp(mode, 'folder')
                p = uigetdir(start, 'Select folder');
                app.refocus();
                if isequal(p, 0), return, end
                value = p;
            else
                multi = ternary(strcmp(role, 'seg'), 'on', 'off');
                [f, p] = uigetfile({'*.*', 'All files'}, 'Select file', start, 'MultiSelect', multi);
                app.refocus();
                if isequal(f, 0), return, end
                if strcmp(role, 'seg')
                    value = fullfile(p, cellstr(f));
                else
                    value = fullfile(p, f);
                end
            end
            app.LastDir = p;
            app.setDatasetFile(k, role, value);
        end

        function file = askSaveFile(app, ext)
            % Ask for a job file name (default: <outputFolder>/<jobName><ext>).
            % Returns '' if cancelled.
            file = '';
            folder = app.Job.outputFolder;
            if isempty(folder), folder = app.LastDir; end
            if ~isempty(app.JobFile) && strcmp(ext, '.json')
                def = app.JobFile;
            else
                def = fullfile(folder, [app.Job.jobName ext]);
            end
            [f, p] = uiputfile(['*' ext], 'Save Osprey job', def);
            app.refocus();
            if isequal(f, 0), return, end
            file = fullfile(p, f);
        end

        function refocus(app)
            % Bring the app window back to the front after a file dialog.
            if isvalid(app.Fig)
                figure(app.Fig);
            end
        end

        function status(app, msg)
            % Show an informational message in the footer.
            app.UI.statusLabel.Text = msg;
            app.UI.statusLabel.FontColor = app.C.navy;
        end

        %% ---------------- top-level actions -------------------------
        function ok = confirmIssues(app)
            % If the job has errors, ask whether to save anyway. Returns true to save.
            ok = true;
            errs = app.Issues(strcmp({app.Issues.severity}, 'error'));
            if isempty(errs), return, end
            % message with a bullet list of (at most) the first five errors
            msg = sprintf('The job has %d error(s):\n\n%s\n\nOsprey will not be able to run it. Save anyway?', ...
                numel(errs), strjoin(cellfun(@(m) ['• ' m], {errs(1:min(5, end)).message}, 'UniformOutput', false), newline));
            sel = uiconfirm(app.Fig, msg, 'Job has errors', 'Options', {'Save anyway', 'Review'}, ...
                'DefaultOption', 2, 'CancelOption', 2, 'Icon', 'warning');
            ok = strcmp(sel, 'Save anyway');
            if ~ok, app.showSection('Review'); end
        end

        function onSave(app, openInOsprey)
            % Save the job as JSON; with OPENINOSPREY, also close the app and load the
            % job in the Osprey GUI (only if the job has no errors).
            if openInOsprey
                errs = app.Issues(strcmp({app.Issues.severity}, 'error'));
                if ~isempty(errs)
                    uialert(app.Fig, 'Please fix the errors listed in the Review section before opening the job in Osprey.', 'Job has errors');
                    app.showSection('Review');
                    return
                end
            elseif ~app.confirmIssues()
                return
            end
            file = app.saveJSON();
            if isempty(file) || ~openInOsprey, return, end
            delete(app.Fig);
            MRSCont = OspreyJob(file, 1);
            MRSCont.colormap.Background  = [255/255 254/255 254/255];
            MRSCont.colormap.LightAccent = [110/255 136/255 164/255];
            MRSCont.colormap.Foreground  = [11/255 71/255 111/255];
            MRSCont.colormap.Accent      = [254/255 186/255 47/255];
            MRSCont.colormapidx          = 1;
            MRSCont.flags.isToolChecked  = 1;
            OspreyGUI(MRSCont);
        end

        function onRunHeadless(app)
            % Save the job and run the full pipeline (RunOspreyJob) after confirmation.
            errs = app.Issues(strcmp({app.Issues.severity}, 'error'));
            if ~isempty(errs)
                uialert(app.Fig, 'Please fix the errors listed in the Review section first.', 'Job has errors');
                app.showSection('Review');
                return
            end
            sel = uiconfirm(app.Fig, ['The full Osprey pipeline (load, process, fit, coreg/seg, quantify, overview, reports) ' ...
                'will run in the MATLAB command window. This can take a while. Continue?'], 'Run headless', ...
                'Options', {'Run', 'Cancel'}, 'DefaultOption', 1, 'CancelOption', 2);
            if ~strcmp(sel, 'Run'), return, end
            file = app.saveJSON();
            if isempty(file), return, end
            dlg = uiprogressdlg(app.Fig, 'Title', 'Running Osprey', 'Message', ['Running ' file], 'Indeterminate', 'on');
            try
                RunOspreyJob(file);
                close(dlg);
                uialert(app.Fig, sprintf('Done. Results are in\n%s', app.Job.outputFolder), 'Osprey', 'Icon', 'success');
            catch err
                close(dlg);
                uialert(app.Fig, err.message, 'Osprey run failed');
            end
        end

        function onNew(app)
            % Start a new job with default settings (asks before discarding changes).
            if app.Dirty
                sel = uiconfirm(app.Fig, 'Discard the current job?', 'New job', 'Options', {'Discard', 'Cancel'}, ...
                    'DefaultOption', 2, 'CancelOption', 2);
                if ~strcmp(sel, 'Discard'), return, end
            end
            app.JobFile = '';
            app.VisibleRoles = ismember(app.Catalog.roles(:, 1), {'metab', 'ref', 't1'})';
            app.updateRoleVisibilityFromData();
            app.setJob(osp_jobDefaults);
            app.Dirty = false;
            app.showSection('Study');
        end

        function onClose(app)
            % Close the app (asks first if there are unsaved datasets).
            if app.Dirty && ~isempty(app.Job.datasets)
                sel = uiconfirm(app.Fig, 'Close without saving the job?', 'Close', 'Options', {'Close', 'Cancel'}, ...
                    'DefaultOption', 2, 'CancelOption', 2);
                if ~strcmp(sel, 'Close'), return, end
            end
            delete(app.Fig);
        end

        function [sel, mode, makeStat] = bidsSelectionDialog(app, ds, rep)
            % Modal dialog to select the datasets to import. MAKESTAT is true
            % if a statistics file should be created from participants.tsv.
            n = numel(ds);
            sel = false(1, n);
            mode = 'cancel';
            makeStat = false;
            d = uifigure('Name', 'Import BIDS datasets', 'Position', centeredPosition(1000, 520), 'WindowStyle', 'modal', 'Color', app.C.bg);
            g = uigridlayout(d, [4 1], 'RowHeight', {24, '1x', 'fit', 40}, 'Padding', 16, 'BackgroundColor', app.C.bg);
            uilabel(g, 'Text', sprintf('Found %d dataset(s). Select the datasets to import (all datasets of a job must share the same sequence).', n), ...
                'FontWeight', 'bold');
            short = @(p) shortPath(p);
            keys = rep.acqKey;
            data = cell(n, 9);
            for ii = 1:n
                data(ii, :) = {strcmp(keys{ii}, keys{1}), ds(ii).label, keys{ii}, rep.seqType{ii}, short(ds(ii).metab), ...
                    short(ds(ii).ref), short(ds(ii).w), short(ds(ii).mm), short(ds(ii).t1)};
            end
            t = uitable(g, 'Data', data, 'ColumnName', {'Import', 'Dataset', 'Acquisition', 'Sequence', 'Metabolite', 'Water ref', 'Short-TE water', 'MM', 'T1'}, ...
                'ColumnEditable', [true false(1, 8)], 'RowName', {}, 'ColumnWidth', {55, 150, 90, 80, 'auto', 'auto', 'auto', 'auto', 'auto'});
            msgs = rep.messages;
            if isempty(msgs), msgs = {'No ambiguities found.'}; end
            ta = uitextarea(g, 'Value', msgs, 'Editable', 'off', 'FontSize', 11);
            ta.Layout.Row = 3;
            g.RowHeight{3} = min(90, 20 + 16 * numel(msgs));
            bg = uigridlayout(g, [1 6], 'ColumnWidth', {120, 120, '1x', 120, 120, 100}, 'Padding', 0, 'BackgroundColor', app.C.bg);
            uibutton(bg, 'Text', 'Select all', 'ButtonPushedFcn', @(~, ~) setCol(true));
            uibutton(bg, 'Text', 'Select none', 'ButtonPushedFcn', @(~, ~) setCol(false));
            cbStat = uicheckbox(bg, 'Text', 'Create stat.csv from participants.tsv', 'Value', false, ...
                'Enable', matlab.lang.OnOffSwitchState(~isempty(rep.participants)), ...
                'Tooltip', 'Not part of BIDS. Used by the Overview group statistics (job.file_stat); replace mode only.');
            uibutton(bg, 'Text', 'Append', 'ButtonPushedFcn', @(~, ~) finish('append'));
            uibutton(bg, 'Text', 'Replace datasets', 'FontWeight', 'bold', 'BackgroundColor', app.C.amber, ...
                'ButtonPushedFcn', @(~, ~) finish('replace'));
            uibutton(bg, 'Text', 'Cancel', 'ButtonPushedFcn', @(~, ~) finish('cancel'));
            d.CloseRequestFcn = @(~, ~) finish('cancel');
            uiwait(d);
            function setCol(v)
                % Tick (V = true) or untick all rows of the import table.
                t.Data(:, 1) = {v};
            end
            function finish(m)
                % Remember the chosen import mode and selection, then close the dialog.
                mode = m;
                % logical row vector of the ticked "Import" rows
                sel  = cell2mat(t.Data(:, 1))';
                makeStat = cbStat.Value;
                uiresume(d);
                delete(d);
            end
        end
    end
end

%% =======================================================================
%% Local helper functions
function pos = centeredPosition(w, h)
    % Window position [x y w h] of a W x H window centred on the screen.
ss  = get(0, 'ScreenSize');
w   = min(w, ss(3) - 40);
h   = min(h, ss(4) - 80);
pos = [max(1, (ss(3) - w) / 2), max(1, (ss(4) - h) / 2), w, h];
end

function v = getPath(s, path)
    % Get the value of a dot-separated field path, e.g. 'MoCo.thresh.thresh'.
parts = strsplit(path, '.');
v = s;
for ii = 1:numel(parts)
    v = v.(parts{ii});
end
end

function s = setPath(s, path, value)
    % Set the value of a dot-separated field path in struct S.
parts = strsplit(path, '.');
% the path parts become nested field names
s = setfield(s, parts{:}, value);
end

function m = includeMode(inc)
    % Classify includeMetabs as 'default', 'full' or 'custom'.
inc = cellstr(inc);
if numel(inc) == 1 && any(strcmp(inc{1}, {'default', 'full'}))
    m = inc{1};
else
    m = 'custom';
end
end

function s = vec2str(v)
    % Format a number or vector for an edit field ("1" or "[0 1]").
if isscalar(v)
    s = num2str(v);
else
    s = mat2str(v);
end
end

function out = ternary(cond, a, b)
    % Inline if: return A if COND is true, otherwise B.
if cond, out = a; else, out = b; end
end

function d = toDouble(x)
    % Convert a table cell (number or text) to double (NaN if invalid).
if isnumeric(x)
    d = double(x);
else
    d = str2double(x);
end
if isempty(d), d = NaN; end
end

function lbl = labelFromPath(p)
    % Dataset label from a file path: "sub-XX[_ses-YY]" if BIDS entities
    % are present, otherwise the file name.
lbl = '';
if isempty(p), return, end
% BIDS subject and session labels (empty if absent)
sub = regexp(p, 'sub-([a-zA-Z0-9]+)', 'tokens', 'once');
ses = regexp(p, 'ses-([a-zA-Z0-9]+)', 'tokens', 'once');
if ~isempty(sub)
    lbl = ['sub-' sub{1}];
    if ~isempty(ses), lbl = [lbl '_ses-' ses{1}]; end
else
    [~, lbl] = fileparts(p);
    lbl = regexprep(lbl, '\.nii$', '');
end
end

function s = shortPath(p)
    % File name with extension of a path (for compact display).
if isempty(p), s = ''; return, end
[~, n, e] = fileparts(p);
s = [n e];
end

function collapseHidden(pnl)
% Remove the space of invisible cards in a stacked section body
try
    body = pnl.Parent;
    row  = pnl.Layout.Row;
    if pnl.Visible
        body.RowHeight{row} = 'fit';
    else
        body.RowHeight{row} = 0;
    end
catch
end
end
