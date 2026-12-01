function lists = osp_jobFileLists(job)
%% lists = osp_jobFileLists(job)
%   Flattens the dataset entries of an Osprey job specification into the
%   per-role file lists used by Osprey job files (files, files_ref, ...).
%
%   A list is only returned for roles where at least one dataset has a
%   file. In that case the list has exactly one entry per dataset (empty
%   entries are kept as '' and reported by osp_jobValidate), as required by
%   OspreyJob.m.
%
%   OUTPUTS:
%       lists = struct with fields files, files_ref, files_w, files_mm,
%               files_mm_ref, files_nii, files_seg, files_sense (only the
%               non-empty ones). Each field is a 1 x nDatasets cell array;
%               files_seg entries are themselves cellstr (1x3 or 1x1).
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

[~, catalog] = osp_jobDefaults;
roles = catalog.roles;
lists = struct;
ds    = job.datasets;
nDs   = numel(ds);
if nDs == 0
    lists.files = {};
    return
end
for rr = 1:size(roles, 1)
    role = roles{rr, 1};
    key  = roles{rr, 2};
    vals = cell(1, nDs);
    for kk = 1:nDs
        v = ds(kk).(role);
        if strcmp(role, 'seg')
            if ischar(v) || isstring(v)
                v = cellstr(v);
            end
            v = v(~cellfun(@isempty, v));
            vals{kk} = reshape(v, 1, []);
        else
            vals{kk} = char(v);
        end
    end
    % does any dataset have a file for this role?
    hasAny = any(~cellfun(@isempty, vals));
    if hasAny || strcmp(role, 'metab')
        lists.(key) = vals;
    end
end
end
