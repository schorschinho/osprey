function ref = readExampleReference(file)
%READEXAMPLEREFERENCE Read a reference-results JSON file.
%   REF = READEXAMPLEREFERENCE(FILE) returns the decoded file with
%   REF.metrics normalised to a struct array with fields name, values,
%   relTol and absTol (NaN when a metric has no tolerance of its own).
%
%   See also exampleReferenceFile, updateExampleReferences.
ref = jsondecode(fileread(file));
if ~isfield(ref, 'defaultRelTol'), ref.defaultRelTol = 0; end
if ~isfield(ref, 'defaultAbsTol'), ref.defaultAbsTol = 0; end
m = ref.metrics;
if isstruct(m)
    m = num2cell(m);
end
out = struct('name', {}, 'values', {}, 'relTol', {}, 'absTol', {});
for k = 1:numel(m)
    s = m{k};
    out(k).name   = s.name;
    out(k).values = reshape(double(s.values), 1, []);
    out(k).relTol = getOr(s, 'relTol', NaN);
    out(k).absTol = getOr(s, 'absTol', NaN);
end
ref.metrics = out;
end

function v = getOr(s, f, d)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
