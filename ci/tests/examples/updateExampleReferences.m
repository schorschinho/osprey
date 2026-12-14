function files = updateExampleReferences(level, names, varargin)
%UPDATEEXAMPLEREFERENCES Run examples and store their results as references.
%   FILES = UPDATEEXAMPLEREFERENCES(LEVEL) runs all examples with data at
%   LEVEL ('noseg' or 'full') and writes their key results (see
%   exampleMetrics) to ci/tests/examples/references/<name>_<level>.json.
%   FILES = UPDATEEXAMPLEREFERENCES(LEVEL, NAMES) only updates the examples
%   NAMES (cellstr of exampleRegistry names).
%
%   Name-value options:
%     'RelTol'  default relative tolerance written to new files (0.05)
%     'AbsTol'  default absolute tolerance written to new files (0)
%   Tolerances already present in an existing reference file (file-wide
%   defaults and per-metric relTol/absTol) are kept.
%
%   Only run this deliberately (e.g. after an intended change of results)
%   and review the diff of the reference files before committing them.
%
%   See also runExampleTests, exampleReferenceFile.

p = inputParser;
p.addRequired('level', @(x) any(strcmpi(x, {'noseg', 'full'})));
p.addOptional('names', {}, @(x) iscellstr(x) || ischar(x) || isstring(x));
p.addParameter('RelTol', 0.05, @isnumeric);
p.addParameter('AbsTol', 0, @isnumeric);
p.parse(level, names, varargin{:});
level = lower(level);
names = cellstr(p.Results.names);

reg = exampleRegistry('data');
if isempty(names) || (numel(names) == 1 && isempty(names{1}))
    names = fieldnames(reg)';
end
files = {};
for ii = 1:numel(names)
    ex = reg.(names{ii});
    if ~strcmp(ex.maxStage, 'overview')
        fprintf('[updateExampleReferences] %s: skipped (only runs up to %s).\n', ex.name, ex.maxStage);
        continue
    end
    work = tempname;
    cleanup = onCleanup(@() removeFolder(work));
    [MRSCont, info] = runExamplePipeline(ex, level, work); %#ok<ASGLU>
    metrics = exampleMetrics(info.outputFolder);

    file = exampleReferenceFile(ex.name, level);
    ref = struct('example', ex.name, 'level', level, 'ospreyVersion', '', ...
        'created', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), ...
        'defaultRelTol', p.Results.RelTol, 'defaultAbsTol', p.Results.AbsTol, ...
        'stages', {info.stages}, 'metrics', []);
    try
        v = jsondecode(fileread(fullfile(exampleRoot(), 'settings', 'version.json')));
        ref.ospreyVersion = v.Version;
    catch
    end
    old = struct('name', {}, 'values', {}, 'relTol', {}, 'absTol', {});
    if isfile(file)
        prev = readExampleReference(file);
        ref.defaultRelTol = prev.defaultRelTol;
        ref.defaultAbsTol = prev.defaultAbsTol;
        old = prev.metrics;
    end
    out = cell(1, numel(metrics));
    for k = 1:numel(metrics)
        s = struct('name', metrics(k).name, 'values', metrics(k).values);
        j = find(strcmp({old.name}, metrics(k).name), 1);
        if ~isempty(j)
            if ~isnan(old(j).relTol), s.relTol = old(j).relTol; end
            if ~isnan(old(j).absTol), s.absTol = old(j).absTol; end
        end
        out{k} = s;
    end
    ref.metrics = out;
    if ~isfolder(fileparts(file)), mkdir(fileparts(file)); end
    fid = fopen(file, 'w');
    fwrite(fid, jsonencode(ref, 'PrettyPrint', true));
    fclose(fid);
    fprintf('[updateExampleReferences] %s: wrote %d metrics to %s\n', ex.name, numel(metrics), file);
    files{end+1} = file; %#ok<AGROW>
    clear cleanup
end
end

function removeFolder(f)
diary off
if isfolder(f), rmdir(f, 's'); end
end
