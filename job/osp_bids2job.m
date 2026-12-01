function [datasets, report] = osp_bids2job(bidsDir, varargin)
%% [datasets, report] = osp_bids2job(bidsDir, Name, Value, ...)
%   Scans a BIDS-formatted directory for MRS data and structural images and
%   returns one Osprey dataset entry (see osp_jobNewDataset) per MRS
%   acquisition. The result can be inserted into an Osprey job
%   specification (job.datasets) and written with osp_writeJobJSON, or
%   loaded into the CreateOspreyJob app ("Import BIDS...").
%
%   Expected layout (sessions are optional):
%       <bidsDir>/sub-<label>/[ses-<label>/]mrs/   MRS data
%       <bidsDir>/sub-<label>/[ses-<label>/]anat/  *_T1w.nii[.gz]
%
%   MRS data can be files (NIfTI-MRS, TWIX .dat, SDAT, P-files, ...) or
%   sub-folders (e.g. sub-01_press/ containing an .sdat, or a folder of
%   DICOM/RDA files). Each item is classified into a file role using the
%   BIDS-MRS suffixes and common naming conventions:
%       metab   : _svs, _mrsi, _act, _metab (default for unmatched data)
%       ref     : _mrsref, _ref, -ref        (water reference, ECC)
%       w       : _w, _water, _h2o, acq-shortTE (short-TE water)
%       mm      : _mm, _metnull, inv-<label>   (metabolite-nulled)
%       mm_ref  : MM tokens combined with a reference token
%       ignored : _unloc, sidecars (.json, .spar, .list, .sin, ...)
%   Items within a session are grouped into datasets by their acquisition
%   (acq-/voi-/run- entities and the remaining name tokens, e.g. 'press'
%   vs. 'megapress'). If several water references exist and none is
%   marked as short-TE water, the JSON sidecar EchoTime is used: the
%   reference with the shortest TE becomes files_w.
%
%   Name-Value options:
%       'participant_label' : cellstr of subjects to include (without 'sub-')
%       'session_label'     : cellstr of sessions to include (without 'ses-')
%       'acq'               : regular expression; keep only datasets whose
%                             acquisition key matches (e.g. 'press$')
%       'rules'             : struct overriding the default regular
%                             expressions (fields metab, ref, w, mm, ignore)
%                             applied to the lower-case name tokens
%       'statFile'          : file name; if given, a .csv statistics file
%                             with one row per dataset is written from
%                             participants.tsv (for job.file_stat)
%
%   OUTPUTS:
%       datasets : struct array of dataset entries (osp_jobNewDataset)
%       report   : struct with fields
%                    .acqKey      acquisition key per dataset
%                    .seqType     sequence type guessed per dataset
%                    .unmatched   cellstr of files that were not assigned
%                    .messages    cellstr of warnings (ambiguities)
%                    .participants table from participants.tsv (or [])
%                    .statFile    statistics file written ('' if none)
%
%   EXAMPLE:
%       [ds, rep] = osp_bids2job('/data/myStudy', 'acq', 'press');
%       job = osp_jobDefaults;  job.datasets = ds;
%       job.outputFolder = '/data/myStudy/derivatives/osprey';
%       osp_writeJobJSON(job, fullfile(job.outputFolder, 'OspreyJob.json'));
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

p = inputParser;
p.addRequired('bidsDir', @(x) ischar(x) || isstring(x));
p.addParameter('participant_label', {}, @(x) ischar(x) || iscellstr(x) || isstring(x));
p.addParameter('session_label', {}, @(x) ischar(x) || iscellstr(x) || isstring(x));
p.addParameter('acq', '', @(x) ischar(x) || isstring(x));
p.addParameter('rules', struct, @isstruct);
p.addParameter('statFile', '', @(x) ischar(x) || isstring(x));
p.parse(bidsDir, varargin{:});
opt = p.Results;
bidsDir = char(bidsDir);
if ~isfolder(bidsDir)
    error('osp_bids2job:noDir', 'BIDS directory not found: %s', bidsDir);
end
partLabels = stripPrefix(cellstr(opt.participant_label), 'sub-');
sesLabels  = stripPrefix(cellstr(opt.session_label), 'ses-');
rules      = defaultRules(opt.rules);

datasets = osp_jobNewDataset();
datasets(1) = [];
report = struct('acqKey', {{}}, 'seqType', {{}}, 'unmatched', {{}}, ...
                'messages', {{}}, 'participants', [], 'statFile', '');

subs = dirNames(bidsDir, '^sub-');
if isempty(subs)
    report.messages{end+1} = sprintf('No sub-* folders found in %s.', bidsDir);
end
for ss = 1:numel(subs)
    subLabel = subs{ss}(5:end);
    if ~isempty(partLabels) && ~isempty(partLabels{1}) && ~any(strcmp(subLabel, partLabels))
        continue
    end
    subDir   = fullfile(bidsDir, subs{ss});
    sessions = dirNames(subDir, '^ses-');
    if isempty(sessions)
        sessions = {''};
    end
    for tt = 1:numel(sessions)
        sesLabel = '';
        if ~isempty(sessions{tt})
            sesLabel = sessions{tt}(5:end);
            if ~isempty(sesLabels) && ~isempty(sesLabels{1}) && ~any(strcmp(sesLabel, sesLabels))
                continue
            end
        end
        sesDir = fullfile(subDir, sessions{tt});
        [newDs, newKeys, newSeq, unmatched, msgs] = scanSession(sesDir, subDir, subLabel, sesLabel, rules);
        if ~isempty(opt.acq)
            % keep datasets whose acquisition key matches the 'acq' expression
            keep = ~cellfun(@isempty, regexpi(newKeys, opt.acq, 'once'));
            newDs = newDs(keep); newKeys = newKeys(keep); newSeq = newSeq(keep);
        end
        datasets = [datasets, newDs]; %#ok<AGROW>
        report.acqKey    = [report.acqKey, newKeys];
        report.seqType   = [report.seqType, newSeq];
        report.unmatched = [report.unmatched, unmatched];
        report.messages  = [report.messages, msgs];
    end
end

% participants.tsv
partFile = fullfile(bidsDir, 'participants.tsv');
if isfile(partFile)
    try
        report.participants = readtable(partFile, 'FileType', 'text', 'Delimiter', '\t');
    catch err
        report.messages{end+1} = sprintf('Could not read participants.tsv: %s', err.message);
    end
end
if ~isempty(opt.statFile)
    report.statFile = writeStatFile(char(opt.statFile), datasets, report);
end
end

%% ------------------------------------------------------------------------
function [ds, keys, seqTypes, unmatched, msgs] = scanSession(sesDir, subDir, subLabel, sesLabel, rules)
    % Scan the mrs/ folder of one session: classify all items, group them
    % into acquisitions and create one dataset per acquisition (with T1).
ds = osp_jobNewDataset(); ds(1) = [];
keys = {}; seqTypes = {}; unmatched = {}; msgs = {};
mrsDir = fullfile(sesDir, 'mrs');
if ~isfolder(mrsDir)
    return
end
items = collectItems(mrsDir);
if isempty(items)
    return
end

% Classify items and determine acquisition group keys
for ii = 1:numel(items)
    [items(ii).role, items(ii).key, items(ii).ent] = classify(items(ii).name, rules);
end
items = items(~strcmp({items.role}, 'ignore'));
if isempty(items)
    return
end
% group items by acquisition key; gIdx(i) = group of item i
[groupKeys, ~, gIdx] = unique({items.key}, 'stable');
% If the session contains a single metabolite acquisition, attach all
% references/water/MM data to it, even if their acq- labels differ
% (e.g. acq-press_svs and acq-shortTE_mrsref).
% groups that contain metabolite data
metabGroups = unique(gIdx(strcmp({items.role}, 'metab')));
if numel(metabGroups) == 1
    gIdx(:) = metabGroups;
end

% Structural image (session-level anat, else subject-level anat)
[t1, nested] = findT1(sesDir, subLabel, sesLabel);
if isempty(t1) && ~strcmp(sesDir, subDir)
    [t1, nested] = findT1(subDir, subLabel, sesLabel);
end
if nested
    msgs{end+1} = sprintf('sub-%s%s: T1w image found in a sub-folder of anat/ (not BIDS-conformant): %s', ...
        subLabel, sesSuffix(sesLabel), t1);
end

for gg = 1:numel(groupKeys)
    g = items(gIdx == gg);
    if isempty(g)
        continue
    end
    d = osp_jobNewDataset();
    d.sub = subLabel;
    d.ses = sesLabel;
    roleList = {g.role};

    metab = g(strcmp(roleList, 'metab'));
    if isempty(metab)
        unmatched = [unmatched, {g.path}]; %#ok<AGROW>
        msgs{end+1} = sprintf('sub-%s%s: no metabolite data found for acquisition ''%s'' (files ignored).', ...
            subLabel, sesSuffix(sesLabel), groupKeys{gg}); %#ok<AGROW>
        continue
    end
    if numel(metab) > 1
        msgs{end+1} = sprintf('sub-%s%s: %d metabolite candidates for acquisition ''%s''; using %s.', ...
            subLabel, sesSuffix(sesLabel), numel(metab), groupKeys{gg}, metab(1).path); %#ok<AGROW>
        unmatched = [unmatched, {metab(2:end).path}]; %#ok<AGROW>
    end
    d.metab = metab(1).path;

    % Water references: split into ref and w using the echo time
    refs = g(strcmp(roleList, 'ref'));
    ws   = g(strcmp(roleList, 'w'));
    if numel(refs) > 1 && isempty(ws)
        % echo time of each reference from its JSON sidecar (NaN if unknown)
        te = arrayfun(@(x) sidecarValue(x.path, 'EchoTime'), refs);
        if all(~isnan(te)) && numel(unique(te)) > 1
            [~, iShort] = min(te);
            ws   = refs(iShort);
            % all other references stay water references (files_ref)
            refs = refs(setdiff(1:numel(refs), iShort));
            msgs{end+1} = sprintf('sub-%s%s: shortest-TE water reference used as short-TE water (files_w): %s', ...
                subLabel, sesSuffix(sesLabel), ws.path); %#ok<AGROW>
        end
    end
    d.ref    = pickOne(refs, 'water reference', subLabel, sesLabel);
    d.w      = pickOne(ws, 'short-TE water', subLabel, sesLabel);
    d.mm     = pickOne(g(strcmp(roleList, 'mm')), 'metabolite-nulled', subLabel, sesLabel);
    d.mm_ref = pickOne(g(strcmp(roleList, 'mm_ref')), 'MM reference', subLabel, sesLabel);
    d.t1     = t1;

    parts = {['sub-' subLabel]};
    if ~isempty(sesLabel), parts{end+1} = ['ses-' sesLabel]; end %#ok<AGROW>
    if ~isempty(groupKeys{gg}), parts{end+1} = groupKeys{gg}; end %#ok<AGROW>
    d.label = strjoin(parts, '_');

    ds(end+1)       = d; %#ok<AGROW>
    keys{end+1}     = groupKeys{gg}; %#ok<AGROW>
    seqTypes{end+1} = guessSeqType(groupKeys{gg}, d.metab); %#ok<AGROW>
end

    function f = pickOne(list, what, subLabel, sesLabel)
        % Path of the first item in LIST; extra candidates are reported as
        % ambiguous in msgs/unmatched.
        f = '';
        if isempty(list), return, end
        f = list(1).path;
        if numel(list) > 1
            msgs{end+1} = sprintf('sub-%s%s: %d %s candidates; using %s.', subLabel, sesSuffix(sesLabel), numel(list), what, f);
            unmatched = [unmatched, {list(2:end).path}];
        end
    end
end

%% ------------------------------------------------------------------------
function items = collectItems(mrsDir)
% Collect MRS data items (files, or folders for multi-file formats)
items = struct('path', {}, 'name', {});
entries = dir(mrsDir);
entries = entries(~startsWith({entries.name}, '.'));
for ee = 1:numel(entries)
    full = fullfile(mrsDir, entries(ee).name);
    if entries(ee).isdir
        allSub = dir(full);
        sub = allSub(~[allSub.isdir] & ~startsWith({allSub.name}, '.'));
        if any(strcmpi({allSub.name}, 'pdata'))
            items(end+1) = struct('path', full, 'name', entries(ee).name); %#ok<AGROW> Bruker
            continue
        end
        % only MRS data files (no sidecars such as .spar/.json)
        dataFiles = sub(arrayfun(@(x) isDataFile(x.name), sub));
        if isempty(dataFiles)
            continue
        end
        exts = cellfun(@lowerExt, {dataFiles.name}, 'UniformOutput', false);
        if numel(dataFiles) > 1 && all(ismember(exts, {'.ima', '.dcm', '.rda', ''}))
            % Multi-file format: specify the folder
            items(end+1) = struct('path', full, 'name', entries(ee).name); %#ok<AGROW>
        else
            for ff = 1:numel(dataFiles)
                [~, base] = splitExt(dataFiles(ff).name);
                nm = entries(ee).name;
                if numel(dataFiles) > 1
                    nm = [nm '_' base]; %#ok<AGROW>
                end
                items(end+1) = struct('path', fullfile(full, dataFiles(ff).name), 'name', nm); %#ok<AGROW>
            end
        end
    elseif isDataFile(entries(ee).name)
        [~, base] = splitExt(entries(ee).name);
        items(end+1) = struct('path', full, 'name', base); %#ok<AGROW>
    end
end
end

function tf = isDataFile(name)
    % True if NAME has the extension of an MRS data format read by Osprey.
ext = lowerExt(name);
tf = ismember(ext, {'.nii', '.nii.gz', '.dat', '.sdat', '.data', '.rda', '.ima', '.dcm', '.7', '.raw', '.lab', '.anon'});
end

function ext = lowerExt(name)
    % Lower-case file extension, treating .nii.gz as one extension.
[~, ~, ext] = splitExt(name);
ext = lower(ext);
end

function [folder, base, ext] = splitExt(name)
    % fileparts that keeps double extensions such as .nii.gz together.
[folder, base, ext] = fileparts(name);
if strcmpi(ext, '.gz')
    [~, base, ext2] = fileparts(base);
    ext = [ext2 ext];
end
end

%% ------------------------------------------------------------------------
function [role, key, ent] = classify(name, rules)
% Split into BIDS entities (key-value) and remaining descriptor tokens
entityKeys = {'sub', 'ses', 'task', 'acq', 'nuc', 'voi', 'rec', 'run', 'echo', 'inv', 'dir', 'ce'};
% split the name into BIDS tokens at underscores
tokens = regexp(name, '[_]', 'split');
ent = struct;
desc = {};
for tt = 1:numel(tokens)
    % 'key-value' token -> {key, value}
    kv = regexp(tokens{tt}, '^([a-zA-Z]+)-(.+)$', 'tokens', 'once');
    if ~isempty(kv) && any(strcmpi(kv{1}, entityKeys))
        ent.(lower(kv{1})) = kv{2};
    else
        % split non-entity tokens further at dashes (e.g. 'SVS-ref')
        desc = [desc, regexp(lower(tokens{tt}), '-', 'split')]; %#ok<AGROW>
    end
end
desc = desc(~cellfun(@isempty, desc));
acq  = '';
if isfield(ent, 'acq'), acq = lower(ent.acq); end
descStr = strjoin(desc, '_');
% true if the descriptor tokens match regular expression re
isMatch = @(re) ~isempty(regexp(descStr, re, 'once'));

if isMatch(rules.ignore)
    role = 'ignore';
else
    isMM  = isMatch(rules.mm) || isfield(ent, 'inv') || ~isempty(regexp(acq, rules.mmAcq, 'once'));
    isRef = isMatch(rules.ref);
    isW   = isMatch(rules.w) || ~isempty(regexp(acq, rules.wAcq, 'once'));
    if isMM && isRef
        role = 'mm_ref';
    elseif isMM
        role = 'mm';
    elseif isW
        role = 'w';
    elseif isRef
        role = 'ref';
    else
        role = 'metab';
    end
end

% Acquisition key: entities that distinguish acquisitions + descriptor
% tokens without role-specific tokens
% words that describe the role, not the acquisition
roleTokens = regexp(rules.roleTokens, '\|', 'split');
base = desc(~ismember(desc, roleTokens));
parts = {};
if ~isempty(acq)
    % strip role words from the acq label (e.g. 'shortte' -> '')
    acqBase = regexprep(acq, rules.acqStrip, '');
    if ~isempty(acqBase), parts{end+1} = ['acq-' acqBase]; end
end
for e = {'voi', 'nuc', 'run'}
    if isfield(ent, e{1}), parts{end+1} = [e{1} '-' ent.(e{1})]; end %#ok<AGROW>
end
parts = [parts, base];
key = strjoin(parts, '_');
end

function rules = defaultRules(user)
    % Default regular expressions for role classification; fields of USER
    % override them.
rules.ignore     = '(^|_)(unloc|localizer|scout)(_|$)';
rules.mm         = '(^|_)(mm|metnull|mmexp|macro|macromolecules?)(_|$)';
rules.mmAcq      = '(^|[^a-z])mm|metnull';
rules.ref        = '(^|_)(ref|mrsref|wref|reference)(_|$)';
rules.w          = '(^|_)(w|water|h2o|shortte|tew)(_|$)';
rules.wAcq       = 'shortte|water|h2o';
rules.roleTokens = 'svs|mrsi|mrsref|ref|wref|reference|act|metab|metabolite|w|water|h2o|shortte|tew|mm|metnull|mmexp|macro|macromolecule|macromolecules|noid';
rules.acqStrip   = '(shortte|water|h2o|metnull|mm)';
f = fieldnames(user);
for ii = 1:numel(f)
    rules.(f{ii}) = user.(f{ii});
end
end

%% ------------------------------------------------------------------------
function [t1, nested] = findT1(folder, subLabel, sesLabel)
% Find the T1-weighted image in <folder>/anat. Standard BIDS places it
% directly in anat/; images in sub-folders of anat/ (e.g. the Osprey
% example data: anat/sub-01/sub-01_ses-01_T1w.nii.gz) are accepted as well.
t1 = ''; nested = false;
anatDir = fullfile(folder, 'anat');
if ~isfolder(anatDir), return, end
cand = [dir(fullfile(anatDir, '*_T1w.nii.gz')); dir(fullfile(anatDir, '*_T1w.nii'))];
if isempty(cand)
    cand = [dir(fullfile(anatDir, '**', '*_T1w.nii.gz')); dir(fullfile(anatDir, '**', '*_T1w.nii'))];
    nested = ~isempty(cand);
end
if isempty(cand), return, end
% Prefer images of this subject/session ...
names = {cand.name};
match = contains(names, ['sub-' subLabel '_']);
if ~isempty(sesLabel)
    match = match & (contains(names, ['ses-' sesLabel '_']) | ~contains(names, 'ses-'));
end
if any(match), cand = cand(match); end
% ... and without acq-/rec- variants (e.g. defaced, MP2RAGE parts)
plain = cand(~contains({cand.name}, {'acq-', 'rec-'}));
if ~isempty(plain), cand = plain; end
t1 = fullfile(cand(1).folder, cand(1).name);
end

function v = sidecarValue(dataPath, key)
    % Numeric value KEY from the JSON sidecar of DATAPATH (NaN if missing).
v = NaN;
[folder, base] = splitExt(dataPath);
if isfolder(dataPath)
    js = [dataPath '.json'];
else
    js = fullfile(folder, [base '.json']);
end
if ~isfile(js), return, end
try
    s = jsondecode(fileread(js));
    if isfield(s, key) && isnumeric(s.(key))
        v = double(s.(key)(1));
    end
catch
end
end

function seq = guessSeqType(key, metabPath)
    % Guess the sequence type from the acquisition key / file name and the
    % JSON sidecar (DIM_EDIT tag).
k = lower([key ' ' metabPath]);
if contains(k, 'hercules')
    seq = 'HERCULES';
elseif contains(k, 'hermes')
    seq = 'HERMES';
elseif contains(k, 'mega')
    seq = 'MEGA';
else
    seq = 'unedited';
end
% Sidecar / NIfTI-MRS dimension tags (if a JSON sidecar is present)
[folder, base] = splitExt(metabPath);
js = fullfile(folder, [base '.json']);
if isfile(js)
    try
        txt = fileread(js);
        if contains(txt, 'DIM_EDIT') && strcmp(seq, 'unedited')
            seq = 'MEGA';
        end
    catch
    end
end
end

%% ------------------------------------------------------------------------
function out = writeStatFile(statFile, datasets, report)
    % Write a statistics .csv (one row per dataset) from participants.tsv:
    % numeric columns are kept, a text 'group' column becomes 1..N.
out = '';
if isempty(report.participants) || isempty(datasets)
    return
end
T = report.participants;
if ~any(strcmp(T.Properties.VariableNames, 'participant_id'))
    return
end
ids = string(T.participant_id);
rows = zeros(numel(datasets), 1);
for kk = 1:numel(datasets)
    r = find(ids == "sub-" + datasets(kk).sub | ids == string(datasets(kk).sub), 1);
    if isempty(r)
        return  % incomplete participant information: do not write
    end
    rows(kk) = r;
end
S = T(rows, :);
S.participant_id = [];
% Osprey expects numeric columns; keep numeric ones and map a categorical
% 'group' column to integers 1..N
vars = S.Properties.VariableNames;
keep = false(1, numel(vars));
for vv = 1:numel(vars)
    col = S.(vars{vv});
    if strcmpi(vars{vv}, 'group') && ~isnumeric(col)
        % group names -> integers 1..N in order of appearance
        [~, ~, S.(vars{vv})] = unique(string(col), 'stable');
        keep(vv) = true;
    else
        keep(vv) = isnumeric(col) || islogical(col);
    end
end
S = S(:, keep);
if width(S) == 0
    return
end
folder = fileparts(statFile);
if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
writetable(S, statFile);
out = statFile;
end

%% ------------------------------------------------------------------------
function names = dirNames(folder, pattern)
    % Sorted names of the sub-folders of FOLDER that match PATTERN.
d = dir(folder);
d = d([d.isdir]);
names = {d.name};
% keep the folder names that match pattern
names = names(~cellfun(@isempty, regexp(names, pattern, 'once')));
names = sort(names);
end

function c = stripPrefix(c, prefix)
    % Remove PREFIX (e.g. 'sub-') from the start of each label.
c = regexprep(c, ['^' prefix], '');
end

function s = sesSuffix(sesLabel)
    % '_ses-<label>' for messages, or '' without sessions.
if isempty(sesLabel), s = ''; else, s = ['_ses-' sesLabel]; end
end
