function reg = exampleRegistry(selection)
%EXAMPLEREGISTRY Example job files under exampledata/ that are tested.
%   REG = EXAMPLEREGISTRY returns a struct whose fields are example names and
%   whose values describe one example job each (see fields below).
%   REG = EXAMPLEREGISTRY('data') returns only examples with shipped data.
%   REG = EXAMPLEREGISTRY('nodata') returns only examples without data.
%
%   Fields of each entry:
%     job          job file relative to exampledata/
%     hasData      true if the data are shipped in exampledata/
%     maxStage     last pipeline stage that is expected to work:
%                  'overview' (full pipeline) or 'process' (e.g. no basis set)
%     seqType      expected MRSCont flags: 'unedited','MEGA','HERMES','HERCULES'
%     method       expected fit method
%     nDatasets    expected number of datasets
%     compareBids  compare the job's file lists with osp_bids2job(dataRoot)
%     stubs        (no-data jobs) files/folders created per subject/session for
%                  parse-only tests; '<p>' is replaced by 'sub-XX_ses-01' and a
%                  trailing '/' creates a folder (with a dummy file inside)
%     afterProcess name of a function MRSCont = f(MRSCont) that is run right
%                  after OspreyProcess (e.g. osp_AverageAllDatasetsAlongExtra)
%     note         free-text note shown in reports
%
%   See also tExampleData, runExampleTests.

if nargin < 1
    selection = 'all';
end

e = struct();

% ---- Examples with data --------------------------------------------------
e.sdat_UnEdited = entry('sdat/UnEdited/jobSDAT.m', true, 'overview', 'unedited', 'Osprey_gLCM');
e.sdat_UnEdited_LCModel = entry('sdat/UnEdited/jobSDAT_LCModel.m', true, 'overview', 'unedited', 'LCModel');
e.sdat_MEGA = entry('sdat/MEGA/jobSDAT_MEGA.m', true, 'overview', 'MEGA', 'Osprey_gLCM');
e.sdat_MEGA_LCModel = entry('sdat/MEGA/jobSDAT_MEGA_LCModel.m', true, 'overview', 'MEGA', 'LCModel');
e.sdat_MEGA_Multidataset = entry('sdat/MEGA/jobSDAT_MEGA_Multidataset.m', true, 'overview', 'MEGA', 'Osprey_gLCM');
e.sdat_MEGA_Multidataset.compareBids = false;   % nested (multi-scan) file lists
e.sdat_MEGA_Multidataset.afterProcess = 'osp_AverageAllDatasetsAlongExtra';
e.sdat_MEGA_Multidataset.note = 'two scans per dataset, averaged along the extra dimension before fitting';
e.sdat_UnEdited_MM = entry('sdat/UnEdited_with_MM_data/jobSDAT_MM.m', true, 'overview', 'unedited', 'Osprey_gLCM');
e.twix_UnEdited = entry('twix/UnEdited/jobTwix.m', true, 'overview', 'unedited', 'Osprey_gLCM');
e.niftimrs_UnEdited = entry('nifti-mrs/jobNIfTIMRS.m', true, 'process', 'unedited', 'Osprey_gLCM');
e.niftimrs_UnEdited.note = '7T STEAM TE 11 ms: no gLCM basis set shipped, tested up to OspreyProcess';

% ---- Examples without data (parse-only) -----------------------------------
T1 = 'anat/<p>_T1w.nii.gz';
e.ima_MEGA = entry('ima/jobIMA.m', false, 'parse', 'MEGA', 'Osprey_gLCM', ...
    {'mrs/<p>_acq-megapress_svs/', 'mrs/<p>_acq-megapress_mrsref/'});
e.rda_UnEdited = entry('rda/jobRDA.m', false, 'parse', 'unedited', 'Osprey_gLCM', ...
    {'mrs/<p>_acq-press_svs.rda', 'mrs/<p>_acq-press_mrsref.rda'});
e.p_MEGA = entry('p/MEGA/jobP_MEGA_Example.m', false, 'parse', 'MEGA', 'Osprey_gLCM', ...
    {'mrs/<p>_acq-megapress_svs.7', T1});
e.p_MEGA_LCModel = entry('p/MEGA/jobP_MEGA_LCModel_Example.m', false, 'parse', 'MEGA', 'LCModel', ...
    {'mrs/<p>_acq-megapress_svs.7', T1});
e.p_UnEdited = entry('p/UnEdited/jobP.m', false, 'parse', 'unedited', 'Osprey_gLCM', ...
    {'mrs/<p>_acq-press_svs.7', T1});
e.twix_MEGA = entry('twix/MEGA/jobTwix_MEGA_Example.m', false, 'parse', 'MEGA', 'Osprey_gLCM', ...
    {'mrs/<p>_acq-megapress_svs.dat', 'mrs/<p>_acq-megapress_mrsref.dat', T1});
e.twix_MEGA_LCModel = entry('twix/MEGA/jobTwix_MEGA_LCModel_Example.m', false, 'parse', 'MEGA', 'LCModel', ...
    {'mrs/<p>_acq-megapress_svs.dat', 'mrs/<p>_acq-megapress_mrsref.dat', T1});
e.twix_HERMES = entry('twix/HERMES/jobTwix_HERMES_Example.m', false, 'parse', 'HERMES', 'Osprey_gLCM', ...
    {'mrs/<p>_acq-hermes_svs.dat', 'mrs/<p>_acq-hermes_mrsref.dat'});
e.twix_HERCULES = entry('twix/HERCULES/jobTwix_HERCULES_Example.m', false, 'parse', 'HERCULES', 'Osprey_gLCM', ...
    {'mrs/<p>_acq-hercules_svs.dat', 'mrs/<p>_acq-hercules_mrsref.dat'});
e.twix_HERCULES_withA = entry('twix/HERCULES/jobTwix_HERCULES_withA_Example.m', false, 'parse', 'HERCULES', 'Osprey_gLCM', ...
    {'mrs/<p>_acq-hercules_svs.dat', 'mrs/<p>_acq-hercules_mrsref.dat'});

names = fieldnames(e);
for ii = 1:numel(names)
    e.(names{ii}).name = names{ii};
end

switch lower(selection)
    case 'all'
        reg = e;
    case 'data'
        reg = keep(e, @(x) x.hasData);
    case 'nodata'
        reg = keep(e, @(x) ~x.hasData);
    otherwise
        error('exampleRegistry:selection', 'Unknown selection ''%s''.', selection);
end
end

function s = entry(job, hasData, maxStage, seqType, method, stubs)
if nargin < 6
    stubs = {};
end
s = struct('name', '', 'job', job, 'hasData', hasData, 'maxStage', maxStage, ...
    'seqType', seqType, 'method', method, 'nDatasets', 2, 'compareBids', hasData, ...
    'stubs', {stubs}, 'afterProcess', '', 'note', '');
end

function r = keep(e, pred)
r = struct();
for f = fieldnames(e)'
    if pred(e.(f{1}))
        r.(f{1}) = e.(f{1});
    end
end
end
