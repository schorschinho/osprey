# Example-data tests

Tests that run the example job files in `exampledata/` (`tExampleData.m`).
They live in a subfolder so that the fast unit tests `runtests('ci/tests')` stay fast.

## Levels

| Level   | What runs | Typical time |
|---------|-----------|--------------|
| `parse` | `OspreyJob` on all 17 example jobs. Jobs without shipped data are parsed against a stub BIDS tree. For jobs with data, the file lists must match `osp_bids2job` on the same dataset. | seconds |
| `noseg` | `parse`, then Job → Load → Process → Fit → Coreg → Quantify → Overview for every example with data. Coreg needs SPM12. | ~30–40 min |
| `full`  | `parse`, then the `noseg` pipeline plus `OspreySeg`. Needs SPM12. | long |

```matlab
addpath ci/tests/examples
runExampleTests('parse')
runExampleTests('noseg')
runExampleTests('noseg', 'Examples', {'sdat_UnEdited', 'sdat_MEGA'})
runExampleTests('full',  'Examples', {'sdat_UnEdited'})
```

You can also use tags directly with the framework:
`runtests('ci/tests/examples', 'Tag', 'Parse')`. The tags are `Parse`, `NoSeg` and `Full`.

Each test copies its job file into a temporary folder and redirects `outputFolder` there, so nothing is written into `exampledata/`.
The test fixture puts *this* checkout first on the MATLAB path, which avoids shadowing by other Osprey checkouts or worktrees.

## Examples

All examples are listed in `exampleRegistry.m`. Each entry gives:
- the job file
- whether data are shipped
- the last stage that should work (`maxStage`)
- the expected sequence type, fit method and number of datasets
- the stub files used by parse-only tests

Two examples have special handling:
- `niftimrs_UnEdited` (7T STEAM, TE 11 ms) is tested up to `OspreyProcess`, because no gLCM basis set ships for it.
- `sdat_MEGA_Multidataset` has two scans per dataset. These are averaged with `osp_AverageAllDatasetsAlongExtra` right after `OspreyProcess` (registry field `afterProcess`), as the job file describes.

## Reference results (regression checks)

`exampleMetrics(outputFolder)` reads the TSV outputs of a run:
- `QM_processed_spectra.tsv`: SNR, linewidths, frequency shift, ...
- `QuantifyResults/<spectrum>_<quant>_*.tsv`: key metabolites only. Amplitudes and CRLBs are left out.

If `references/<example>_<level>.json` exists, a pipeline test compares these metrics with it. Without a file, the test only runs the sanity checks and logs that no reference is stored. No references are stored yet.

To create or refresh references, for example after a deliberate change of results:

```matlab
updateExampleReferences('noseg')                     % all examples with data
updateExampleReferences('noseg', {'sdat_UnEdited'}, 'RelTol', 0.02)
```

Review the diff of the JSON files before committing them.

Reference file format:
- file-wide `defaultRelTol` / `defaultAbsTol`
- `metrics: [{name, values, relTol?, absTol?}]`, with one value per dataset

A value passes if it is within `absTol` or `relTol·|ref|`. Per-metric tolerances that you edit by hand are kept when the file is regenerated.
