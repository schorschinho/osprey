# CLAUDE.md

Guidance for Claude Code when working in this repository.

## What this is
Osprey is an all-in-one MATLAB suite for processing, linear-combination modeling and
quantification of in-vivo MRS data (unedited, MEGA, HERMES, HERCULES, MRSI). Version is
stored in `settings/version.json` (read by `utilities/getCurrentVersion.m`). Active release
branch: `Osprey3.0`; PRs normally target `develop`.

## Pipeline architecture
Every module takes and returns the central data container struct `MRSCont`:

```
OspreyJob(jobFile) -> OspreyLoad -> OspreyProcess -> OspreyFit -> OspreyCoreg -> OspreySeg -> OspreyQuantify -> OspreyOverview
```

- `job/OspreyJob.m` parses a job file (`.m` script or `.json`; CSV jobs are rejected) into `MRSCont`
  (defaults come from `settings/OspreySettings.m`). `MRSCont.opts.*` holds all options,
  `MRSCont.files*` the per-dataset file lists, `MRSCont.flags.*` the state.
- `utilities/RunOspreyJob.m` runs the full pipeline headless (basis of the compiled version).
- `OspreyCoreg`/`OspreySeg` require SPM12 (`utilities/osp_find_spm12.m`, `osp_set_spm_path.m`).
- Fitting methods: `Osprey_gLCM` (default in 3.0, driven by *model-procedure* JSON files in
  `libraries/FID-A/fitTools/fitModels/Osprey_gLCM/fitClass/model-procedures/`) and
  `LCModel` (wrapper in `fit/code/LCMwrapper/`). The legacy `Osprey` model is no longer
  accepted in job files (`OspreyJob` errors with `OspreyJob:legacyFitMethod`); its code paths
  in `fit/` and `GUI/` still exist but are unreachable from new jobs.

## Directory map
| Folder | Purpose |
|---|---|
| `GUI/` | Main GUI: `Osprey.m` launcher, `OspreyGUI.m` (classic `figure` + GUI Layout Toolbox `uix.*` + Widgets Toolbox), `osp_ini*/osp_on*/osp_update*` callbacks |
| `job/` | Job parsing (`OspreyJob.m`), job model/writers (`osp_job*.m`, `osp_writeJob*.m`), job-builder app `CreateOspreyJob.m` (uifigure), BIDS → job (`osp_bids2job.m`, `OspreyBIDSApp.m`) |
| `load/` | `OspreyLoad.m` + vendor readers `osp_Load*` (SDAT, DATA, RDA, DICOM, Twix, P, NIfTI-MRS, Bruker); format detection in `osp_detDataType.m` |
| `process/` | `OspreyProcess.m` + coil combination, alignment, ECC, export (`osp_saveLCM`, `osp_saveNII`, ...) |
| `fit/code/` | `OspreyFit.m`, `osp_fitInitialise.m` (basis-set picking), `osp_fit_gLCM.m`, LCModel wrapper |
| `fit/basissets/` | Basis-set library (auto-picked by vendor/sequence/TE when `basisSetFile` empty) |
| `coreg/`, `seg/` | Voxel co-registration / SPM12 segmentation |
| `quantify/` | `OspreyQuantify.m`, `OspreyQuantifyMRSI.m`, relaxation atlas |
| `overview/`, `plot/` | Group overview stats, `osp_plot*`, `OspreyHTMLReport.m` |
| `settings/` | `OspreySettings.m` (defaults), `listValidBasisFunctionNames.m`, `version.json` |
| `utilities/` | Helpers (`RunOspreyJob`, `CompileOspreyStandalone`, BIDS helpers `GenerateBIDSStructure`, `osp_WriteBIDsTable`) |
| `libraries/` | Bundled third-party code (FID-A with `io_*`/`op_*`, dicm2nii, LCModel, ...). Treat as vendored; avoid editing unless necessary |
| `ci/` | CI tests and job files; `ci/rawdata_CI/` test data; Azure pipeline YAMLs; `ci/tests/` unit tests for the job model/app/BIDS |
| `exampledata/` | Example data (BIDS layout: `sub-XX/ses-01/{mrs,anat}`, `_acq-<seq>_svs`/`_mrsref` names, vendor formats kept) + richly commented example job files per vendor (`exampledata/*/job*.m`) — the best reference for `.m` job syntax. ima/rda/p/twix-MEGA/HERMES/HERCULES ship jobs only (no data) |
| `docs_source/` | Bookdown sources of the documentation website (`03-jobfiles.Rmd` documents job files) |

## Conventions
- `Osprey*.m` = top-level module entry points; `osp_*` = internal helpers;
  GUI callbacks `osp_ini*` / `osp_on*` / `osp_update*`; FID-A I/O `io_*`, operations `op_*`.
- Job/opts field names are case-sensitive and partly irregular — e.g. `opts.savejMRUI`
  (lowercase j), JSON key `MM3coModel` ↔ `opts.fit.coMM3`, `FWHMMM3co` ↔ `opts.fit.FWHMcoMM3`,
  `ECCmetab` ↔ `opts.ECC.raw`, `SubSpecOrder` ↔ `opts.Order`. Check `job/OspreyJob.m` before
  adding/renaming keys; keep `.m`, `.json` and the job-builder app in sync
  (`job/osp_jobDefaults.m` is the single source of truth for app defaults/choices).
- All file lists (`files`, `files_ref`, `files_w`, `files_mm`, `files_mm_ref`, `files_nii`,
  `files_seg`, `files_sense`) must either be empty or have one entry per dataset.
- `opts.fit.style` no longer affects modeling in 3.0 (not written by the job builder), but
  `OspreySettings` still sets a default because plotting code (`osp_plotRaincloud`,
  `osp_plotMRSImap`, `GUI/osp_onPrint`) reads it — don't remove the default without fixing those.
- Target MATLAB: the dev machine runs R2022a — avoid newer-only APIs (e.g. `theme`,
  `uigridlayout` features after R2022a) or guard them with `isMATLABReleaseOlderThan`/`verLessThan`.
- Required toolboxes: Optimization, Statistics & Machine Learning. GUI additionally needs GUI
  Layout Toolbox and Widgets Toolbox (checked by `GUI/osp_Toolbox_Check.m`).

## Testing
- Fast unit tests (no SPM, seconds): `runtests('ci/tests')` — job model round-trip,
  `OspreyJob` parsing, BIDS scanner, job-builder app.
- Example-data tests (`ci/tests/examples/`, see its README): `runExampleTests('parse')`
  (seconds, all 17 example jobs), `'noseg'` (full pipeline without Seg on the examples with
  data, ~30–40 min), `'full'` (incl. Seg, slow). Examples are registered in
  `exampleRegistry.m`; optional regression references in `references/*.json` are written
  with `updateExampleReferences` (none stored yet). Only run `noseg`/`full` when asked.
- Full CI (slow, minutes–hours, needs SPM12): `ci/UnitTest.m` runs `ci/Osp_*_CL_*.m` on
  `ci/rawdata_CI`. Don't launch it unless asked.
- When using the MATLAB MCP tools: never call `restoredefaultpath` (breaks the MCP link).
  Add Osprey with `addpath(genpath(<repo>))` only if not already on the path, and be aware
  that the main checkout and worktrees can shadow each other on the path.

## Job builder & BIDS
- `CreateOspreyJob` (launched from the Osprey start screen) builds a job interactively and
  writes `.json` (primary) or a commented `.m` job.
- `osp_bids2job(bidsDir)` scans a BIDS dataset (`sub-*/[ses-*/]mrs` + `anat`) and returns
  dataset entries; `OspreyBIDSApp(bids_dir, output_dir, analysis_level, ...)` is the BIDS-App
  style CLI that writes (and optionally runs) the job into `derivatives/osprey`.
