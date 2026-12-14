function metrics = exampleMetrics(outputFolder, metabolites)
%EXAMPLEMETRICS Key results of an Osprey run, read from its TSV outputs.
%   METRICS = EXAMPLEMETRICS(OUTPUTFOLDER) reads
%     OUTPUTFOLDER/QM_processed_spectra.tsv            (SNR, linewidths, ...)
%     OUTPUTFOLDER/QuantifyResults/<spec>_<quant>_*.tsv (metabolite estimates)
%   and returns a struct array with fields
%     name    e.g. 'QM/Cr_SNR' or 'A_tCr_Voxel_1_Basis_1/tNAA'
%     values  row vector, one value per dataset
%   Amplitudes (amplMets) and CRLBs are not included; quantification tables
%   are reduced to the key METABOLITES (default: see below) that exist.
%
%   METRICS = EXAMPLEMETRICS(OUTPUTFOLDER, METABOLITES) uses a custom list.
%
%   See also updateExampleReferences, tExampleData.

if nargin < 2 || isempty(metabolites)
    metabolites = {'tNAA', 'tCr', 'tCho', 'mI', 'Glx', 'Glu', 'Gln', 'GABA', ...
                   'GABAplus', 'GSH', 'Lac', 'NAAG', 'Asp', 'Tau'};
end
metrics = struct('name', {}, 'values', {});

qm = fullfile(outputFolder, 'QM_processed_spectra.tsv');
if isfile(qm)
    metrics = addTable(metrics, 'QM', readTsv(qm), {});
end

qFiles = dir(fullfile(outputFolder, 'QuantifyResults', '*.tsv'));
for ii = 1:numel(qFiles)
    [~, stem] = fileparts(qFiles(ii).name);
    if contains(stem, {'amplMets', 'CRLB'})
        continue
    end
    T = readTsv(fullfile(qFiles(ii).folder, qFiles(ii).name));
    metrics = addTable(metrics, stem, T, metabolites);
end
end

function metrics = addTable(metrics, prefix, T, keepCols)
cols = T.Properties.VariableNames;
if ~isempty(keepCols)
    cols = cols(ismember(cols, keepCols));
end
for c = 1:numel(cols)
    v = T.(cols{c});
    if ~isnumeric(v)
        continue
    end
    metrics(end+1).name = sprintf('%s/%s', prefix, cols{c}); %#ok<AGROW>
    metrics(end).values = v(:)';
end
end

function T = readTsv(file)
opts = detectImportOptions(file, 'FileType', 'text', 'Delimiter', '\t');
opts.VariableNamingRule = 'preserve';
T = readtable(file, opts);
end
