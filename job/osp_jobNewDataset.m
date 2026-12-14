function ds = osp_jobNewDataset(label)
%% ds = osp_jobNewDataset(label)
%   Returns an empty dataset entry for an Osprey job specification
%   (see osp_jobDefaults). Each dataset bundles all files that belong to
%   one acquisition: metabolite data, water references, metabolite-nulled
%   data, and structural images.
%
%   Fields:
%       label   display label (e.g. 'sub-01_ses-01')
%       sub     BIDS subject label (optional)
%       ses     BIDS session label (optional)
%       metab   metabolite data file or folder   -> files
%       ref     water reference (ECC)            -> files_ref
%       w       short-TE water                   -> files_w
%       mm      metabolite-nulled data           -> files_mm
%       mm_ref  MM water reference               -> files_mm_ref
%       t1      structural image / DICOM folder  -> files_nii
%       seg     cellstr: {GM, WM, CSF} or {4D}   -> files_seg
%       sense   SENSE reference                  -> files_sense
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

if nargin < 1
    label = '';
end
ds = struct('label', label, 'sub', '', 'ses', '', ...
            'metab', '', 'ref', '', 'w', '', 'mm', '', 'mm_ref', '', ...
            't1', '', 'seg', {{}}, 'sense', '');
end
