function p = osp_jobAbsPath(p)
%% p = osp_jobAbsPath(p)
%   Returns the absolute path of P. Existing folders are resolved to their
%   canonical path (without '.' / '..'); other relative paths are taken
%   relative to the current folder. Does not require Java.
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

p = char(p);
if isempty(p)
    return
end
if isfolder(p)
    d = dir(p);
    d = d(strcmp({d.name}, '.'));
    if ~isempty(d)
        p = d(1).folder;
        return
    end
end
isAbs = startsWith(p, {'/', '\'}) || ~isempty(regexp(p, '^[A-Za-z]:[\\/]', 'once'));
if ~isAbs
    p = fullfile(pwd, p);
end
end
