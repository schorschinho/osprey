function jobStruct = osp_readJobJSON(jobFile)
%% jobStruct = osp_readJobJSON(jobFile)
%   Reads and decodes an Osprey JSON job file.
%
%   Handles two flavours of JSON job files:
%     - valid JSON with escaped backslashes (written by osp_writeJobJSON
%       and the CreateOspreyJob app of Osprey 3.0 and later), and
%     - legacy job files with unescaped Windows paths (e.g. "C:\data"),
%       written by earlier versions of the job-creation GUI or by hand.
%   Curly quotes pasted from word processors are replaced by plain quotes.
%
%   AUTHOR:
%       Osprey development team (Johns Hopkins University)

fid = fopen(jobFile, 'r', 'n', 'UTF-8');
if fid < 0
    error('osp_readJobJSON:cannotOpen', 'Could not open job file %s.', jobFile);
end
str = fread(fid, inf, '*char')';
fclose(fid);

% Replace curly double quotes (and preceding whitespace) by plain quotes
str = regexprep(str, '[ \t\n]*[\x{201C}\x{201D}]', '"');

% Legacy files contain single (unescaped) backslashes in Windows paths.
% Escaped files always contain the sequence '\\' wherever a backslash
% occurs, so only escape if no escaped backslash is present at all.
if contains(str, '\') && ~contains(str, '\\')
    str = strrep(str, '\', '\\');
end

jobStruct = jsondecode(str);
end
