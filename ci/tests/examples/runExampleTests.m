function results = runExampleTests(level, varargin)
%RUNEXAMPLETESTS Run the exampledata test suite at a given level.
%   RESULTS = RUNEXAMPLETESTS(LEVEL) runs tExampleData at LEVEL:
%     'parse'  - parse all 17 example jobs (fast, seconds)
%     'noseg'  - 'parse' + full pipeline without segmentation on all
%                examples with data (minutes; Coreg needs SPM12)
%     'full'   - 'parse' + full pipeline including OspreySeg (slow; SPM12)
%   Key results are compared with stored references (see
%   updateExampleReferences) when those exist.
%
%   RESULTS = RUNEXAMPLETESTS(LEVEL, 'Examples', NAMES) restricts the run to
%   the exampleRegistry entries NAMES (cellstr), e.g. {'sdat_UnEdited'}.
%   'Verbosity' (default 2) is passed to the text output plugin.
%
%   Example:
%       runExampleTests('parse')
%       runExampleTests('noseg', 'Examples', {'sdat_UnEdited', 'sdat_MEGA'})
%
%   See also tExampleData, exampleRegistry, updateExampleReferences.

import matlab.unittest.TestSuite
import matlab.unittest.TestRunner
import matlab.unittest.selectors.HasTag
import matlab.unittest.selectors.HasParameter
import matlab.unittest.plugins.TestRunProgressPlugin
import matlab.unittest.plugins.DiagnosticsOutputPlugin

p = inputParser;
p.addRequired('level', @(x) any(strcmpi(x, {'parse', 'noseg', 'full'})));
p.addParameter('Examples', {}, @(x) iscellstr(x) || ischar(x) || isstring(x));
p.addParameter('Verbosity', 2, @isnumeric);
p.parse(level, varargin{:});
level = lower(level);
names = cellstr(p.Results.Examples);
names = names(~cellfun(@isempty, names));

here = fileparts(mfilename('fullpath'));
addpath(here);   % helpers (exampleRegistry, ...) must be callable
reg = exampleRegistry('all');
unknown = setdiff(names, fieldnames(reg));
if ~isempty(unknown)
    error('runExampleTests:unknownExample', 'Unknown example(s): %s. Valid: %s', ...
        strjoin(unknown, ', '), strjoin(fieldnames(reg), ', '));
end

suite = TestSuite.fromFile(fullfile(here, 'tExampleData.m'));
switch level
    case 'parse', tags = {'Parse'};
    case 'noseg', tags = {'Parse', 'NoSeg'};
    case 'full',  tags = {'Parse', 'Full'};
end
keep = false(size(suite));
for t = tags
    keep = keep | arrayfun(@(s) any(strcmp(s.Tags, t{1})), suite);
end
suite = suite(keep);
if ~isempty(names)
    sel = false(size(suite));
    for ii = 1:numel(suite)
        prm = suite(ii).Parameterization;
        sel(ii) = ~isempty(prm) && any(strcmp(prm(1).Name, names));
    end
    suite = suite(sel);
end
fprintf('[runExampleTests] level ''%s'': %d test(s)\n', level, numel(suite));

runner = TestRunner.withNoPlugins;
runner.addPlugin(TestRunProgressPlugin.withVerbosity(p.Results.Verbosity));
runner.addPlugin(DiagnosticsOutputPlugin('LoggingLevel', 1, 'OutputDetail', 2));
results = runner.run(suite);

% ---- summary -----------------------------------------------------------------
T = table(string({results.Name})', [results.Passed]', [results.Failed]', [results.Incomplete]', ...
    round([results.Duration]', 1), 'VariableNames', {'Test', 'Passed', 'Failed', 'Incomplete', 'Seconds'});
if ~strcmp(level, 'parse')
    ref = strings(height(T), 1);
    for ii = 1:height(T)
        tok = regexp(T.Test(ii), '\(\w+Example=(\w+)\)', 'tokens', 'once');
        if contains(T.Test(ii), 'pipeline') && ~isempty(tok)
            if isfile(exampleReferenceFile(tok{1}, level)), ref(ii) = "compared"; else, ref(ii) = "none stored"; end
        end
    end
    T.Reference = ref;
end
disp(T);
fprintf('[runExampleTests] %d passed, %d failed, %d incomplete (%.0f s)\n', ...
    nnz([results.Passed]), nnz([results.Failed]), nnz([results.Incomplete]), sum([results.Duration]));
end
