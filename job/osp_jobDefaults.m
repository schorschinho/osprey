function [job, catalog] = osp_jobDefaults()
%% [job, catalog] = osp_jobDefaults()
%   Returns the canonical Osprey job specification with default values for
%   every option that can be stored in an Osprey job file, together with a
%   catalogue of allowed values, labels and tooltips.
%
%   The job specification ("spec") is the in-memory representation shared
%   by the CreateOspreyJob app, the BIDS scanner (osp_bids2job), and the
%   job writers (osp_writeJobJSON, osp_writeJobM). Field names follow the
%   JSON job-file keys understood by OspreyJob.m, with native MATLAB types
%   (numbers, logicals, cell arrays) instead of strings.
%
%   USAGE:
%       [job, catalog] = osp_jobDefaults;
%
%   OUTPUTS:
%       job      = struct with all job options (see below) and an empty
%                  struct array job.datasets (one element per dataset).
%       catalog  = struct; catalog.(field) has fields
%                    .label    human-readable label
%                    .tooltip  explanation shown in the app
%                    .items    allowed values (cellstr) for enumerations
%                  plus catalog.roles (file roles of a dataset) and
%                  catalog.metabolites / catalog.mm (valid basis functions).
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)
%
%   HISTORY:
%       2026-11-30: First version (Osprey 3.0 job builder).

%%% 1. STUDY %%%
job.jobName             = 'OspreyJob';      % file name of the job (no extension)
job.seqType             = 'unedited';
job.editTarget          = {'none'};
job.dataScenario        = 'invivo';
job.MultiVoxel          = 'SVS';

%%% 2. PROCESSING %%%
job.SpecReg             = 'RobSpecReg';
job.SubSpecAlignment    = struct('mets', 'L2Norm', 'mm', 'none');
job.UnstableWater       = 0;
job.SubSpecOrder        = [];
job.ECCmetab            = 1;
job.ECCmm               = 1;
job.undoPhaseCycle      = 1;
job.MoCo                = struct('target', 'none', ...
                                 'thresh', struct('thresh', 0.8, 'ph_thresh', 0.9, 'last_resort_thresh', 0.6));

%%% 3. FITTING %%%
job.method              = 'Osprey_gLCM';
job.ModelProcedure      = osp_jobDefaultModelProcedure('unedited', {'none'}, false);
job.includeMetabs       = {'default'};
job.range               = [0.5 4.0];
job.rangeWater          = [2.0 7.4];
job.bLineKnotSpace      = 0.4;
job.fitMM               = 1;
job.MM3coModel          = 'none';
job.FWHMMM3co           = 14;
job.GAP                 = struct();         % e.g. GAP.A = [1.2 1.95]
job.basisSet            = '';               % basis set file or folder ('' = automatic)
job.controlFile         = '';               % LCModel control file template
job.customLCModelBinary = '';               % custom LCModel binary

%%% 4. QUANTIFICATION %%%
job.RelaxationAtlas     = 0;
job.RelaxationAtlasAge  = 0;
job.file_stat           = '';

%%% 5. OUTPUT %%%
job.outputFolder        = '';
job.saveLCM             = 0;
job.savejMRUI           = 0;
job.saveVendor          = 0;
job.saveNII             = 0;
job.savePDF             = 0;
job.exportParams        = '';               % '' = do not export fit parameters
job.deface              = 0;
job.cosmetics           = struct('LB', 0, 'Zoom', 2.75);

%%% 6. DATASETS %%%
job.datasets            = osp_jobNewDataset();
job.datasets(1)         = [];

if nargout < 2
    return
end

%%% CATALOGUE %%%
c = struct;
c.jobName           = entry('Job name', 'File name of the job file (without extension). The Osprey container is saved as <job name>.mat in the output folder.');
c.seqType           = entry('Sequence type', 'Editing scheme of the metabolite acquisition.', {'unedited','MEGA','HERMES','HERCULES'});
c.editTarget        = entry('Editing target(s)', 'Metabolite(s) targeted by spectral editing.');
c.editTargetItems.unedited  = {'none'};
c.editTargetItems.MEGA      = {'GABA','GSH','Lac','PE322','PE398'};
c.editTargetItems.HERMES    = {'GABA, GSH','GABA, Lac','NAA, NAAG'};
c.editTargetItems.HERCULES  = {'GABA, GSH','GABA, Lac','NAA, NAAG'};
c.dataScenario      = entry('Data scenario', ['invivo: standard in-vivo data. phantom: phantom data (baseline knot spacing 1 ppm, no MM/lipid basis functions). ' ...
                            'Series: multi-dimensional series (e.g. TE series) to be modeled jointly with Osprey_gLCM.'], {'invivo','phantom','Series'});
c.MultiVoxel        = entry('Localization', 'SVS: single-voxel spectroscopy. MRSI: MR spectroscopic imaging.', {'SVS','MRSI'});
c.SpecReg           = entry('Spectral registration', ['RobSpecReg: robust spectral registration with water/lipid removal and weighted averaging (default). ' ...
                            'ProbSpecReg: probabilistic alignment to the median. RestrSpecReg: frequency-restricted alignment (uses the fit range). none: no alignment.'], ...
                            {'RobSpecReg','ProbSpecReg','RestrSpecReg','none'});
c.SubSpecAlignment  = entry('Sub-spectrum alignment', 'Alignment of edited sub-spectra (edited data only).', {'L2Norm','L1Norm','none'});
c.UnstableWater     = entry('Unstable water residual', 'Use a more robust sub-spectrum alignment for data with an unstable residual water signal.');
c.SubSpecOrder      = entry('Sub-spectrum order', 'Optional re-ordering of the sub-spectra (e.g. [2 1 4 3]). Leave empty for automatic detection.');
c.ECCmetab          = entry('Eddy-current correction (metabolite)', 'Perform ECC of the metabolite data using the water reference. A single value applies to all datasets; a vector specifies it per dataset.');
c.ECCmm             = entry('Eddy-current correction (MM)', 'Perform ECC of the metabolite-nulled data.');
c.undoPhaseCycle    = entry('Undo phase cycling (NIfTI-MRS)', 'Undo the phase cycle stored in NIfTI-MRS files during loading.');
c.MoCo              = entry('MRSI motion correction', 'Shot-to-shot correction target for MRSI data.', {'none','full','fullNoPhase'});
c.method            = entry('Fitting algorithm', ['Osprey_gLCM: generalized linear-combination model driven by model-procedure files (default; cite Zoellner et al., MRM 2024). ' ...
                            'LCModel: external LCModel (exports .RAW files automatically). The legacy ''Osprey'' model is no longer supported.'], {'Osprey_gLCM','LCModel'});
c.ModelProcedure    = entry('Model procedures', 'gLCM model-procedure JSON files: one per sub-spectrum to be modeled (metab), plus water reference (ref), short-TE water (w) and metabolite-nulled (mm) data.');
c.includeMetabs     = entry('Included basis functions', 'default: Osprey default set. full: every basis function in the basis set. custom: pick metabolites below.', {'default','full','custom'});
c.range             = entry('Metabolite fit range [ppm]', 'Lower and upper limit of the metabolite fit range.');
c.rangeWater        = entry('Water fit range [ppm]', 'Lower and upper limit of the water fit range.');
c.bLineKnotSpace    = entry('Baseline knot spacing [ppm]', 'Spline baseline knot spacing. Inf = no baseline (LCModel only).');
c.fitMM             = entry('Add MM/lipid basis functions', 'Add parametrized macromolecule and lipid basis functions to the basis set.');
c.MM3coModel        = entry('Co-edited MM3 model', 'Model of the co-edited macromolecule signal at 3 ppm (GABA editing).', {'none','3to2MM','3to2MMsoft','1to1GABA','1to1GABAsoft','freeGauss','fixedGauss'});
c.FWHMMM3co         = entry('MM3 FWHM [Hz]', 'Linewidth of the co-edited MM3 signal.');
c.GAP               = entry('Fit-range gaps [ppm]', 'Exclude a ppm range from the LCModel fit of a spectrum (A for unedited/OFF, diff1 for difference spectra) and gap limits.');
c.basisSet          = entry('Basis set', 'Basis set .mat file, or folder containing basis sets. Leave empty to let Osprey pick the basis set automatically from vendor, sequence and TE.');
c.controlFile       = entry('LCModel control file', 'Optional LCModel control-file template (.control).');
c.customLCModelBinary = entry('Custom LCModel binary', 'Optional path to an LCModel executable to use instead of the bundled one.');
c.RelaxationAtlas   = entry('Relaxation atlas', 'Use the literature relaxation-time atlas for water-scaled quantification.');
c.RelaxationAtlasAge = entry('Age-dependent atlas correction', 'Apply age-dependent relaxation correction (requires an age column in the stat file).');
c.file_stat         = entry('Statistics/covariate file (.csv)', 'Optional .csv file with one row per dataset. Columns start with the measure name; use ''group'' with integers 1..N for group membership.');
c.outputFolder      = entry('Output folder', 'Folder for the Osprey container, figures, reports and exported files. Created if it does not exist.');
c.saveLCM           = entry('LCModel .RAW', 'Export processed spectra as LCModel-readable files.');
c.savejMRUI         = entry('jMRUI .txt', 'Export processed spectra as jMRUI-readable files.');
c.saveVendor        = entry('Vendor format', 'Export processed spectra in the vendor format (SDAT/SPAR, RDA, P).');
c.saveNII           = entry('NIfTI-MRS', 'Export processed spectra as NIfTI-MRS.');
c.savePDF           = entry('PDF figures', 'Save PDF figures of every module and dataset.');
c.exportParams      = entry('Export fit parameters to', 'Folder to save a .mat file with the compiled fit parameters. Leave empty to skip.');
c.deface            = entry('Deface structural images', 'Deface structural images in the coreg/seg figures (HIPAA compliance).');
c.cosmetics         = entry('Display cosmetics', 'Line broadening [Hz] and zoom of spectra in figures (.m job files only).');

% File roles of a dataset: {field in dataset struct, job-file key, label, description, isFolderAllowed}
c.roles = { ...
    'metab',  'files',        'Metabolite data',         'Water-suppressed metabolite data (required).',                                   true;
    'ref',    'files_ref',    'Water reference (ECC)',   'Water-unsuppressed reference acquired with the same sequence (coil combination, eddy-current correction).', true;
    'w',      'files_w',      'Short-TE water',          'Additional water data for water-scaled quantification (e.g. short-TE water).',   true;
    'mm',     'files_mm',     'Metabolite-nulled (MM)',  'Metabolite-nulled data for experimental macromolecule modeling.',                true;
    'mm_ref', 'files_mm_ref', 'MM water reference',      'Water reference for the metabolite-nulled data.',                                true;
    't1',     'files_nii',    'T1-weighted image',       'Structural image (NIfTI .nii/.nii.gz, or a DICOM folder for GE data) for co-registration and segmentation.', true;
    'seg',    'files_seg',    'External segmentation',   'Pre-computed segmentation: GM, WM and CSF NIfTI files (3 files) or a single 4D NIfTI.', false;
    'sense',  'files_sense',  'SENSE reference',         'Coil-sensitivity reference data (PRIAM).',                                       true};

% Valid basis-function names (first alias of each entry)
c.metabolites = firstNames(listValidBasisFunctionNames('mets'));
c.mm          = firstNames(listValidBasisFunctionNames('mm'));

catalog = c;
end

function e = entry(label, tooltip, items)
    % Create a catalogue entry with label, tooltip and allowed values.
e.label   = label;
e.tooltip = tooltip;
if nargin < 3
    items = {};
end
e.items   = items;
end

function names = firstNames(list)
    % First (default) name of each basis function; aliases are dropped.
names = cell(size(list));
for ii = 1:numel(list)
    if iscell(list{ii})
        names{ii} = list{ii}{1};
    else
        names{ii} = list{ii};
    end
end
end
