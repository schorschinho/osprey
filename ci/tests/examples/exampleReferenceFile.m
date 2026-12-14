function file = exampleReferenceFile(name, level)
%EXAMPLEREFERENCEFILE Path of the stored reference results of an example.
%   FILE = EXAMPLEREFERENCEFILE(NAME, LEVEL) returns
%   ci/tests/examples/references/<NAME>_<LEVEL>.json (the file may not
%   exist). LEVEL is 'noseg' or 'full' (results differ because tissue
%   correction is only available after segmentation).
%
%   Reference file format (JSON):
%     example, level, ospreyVersion, created   - provenance
%     defaultRelTol, defaultAbsTol             - tolerances used when a metric
%                                                has none of its own
%     metrics: [{name, values, relTol?, absTol?}, ...]
%   A value passes if |actual - ref| <= absTol OR <= relTol*|ref|.
%
%   See also updateExampleReferences, exampleMetrics.
file = fullfile(fileparts(mfilename('fullpath')), 'references', ...
    sprintf('%s_%s.json', name, lower(level)));
end
