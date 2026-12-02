function tf = osp_isLacPlusSpectrum(specName, editTarget)
%%  tf = osp_isLacPlusSpectrum(specName, editTarget)
%   Decides whether the combination Lac+ (Lac + co-edited MM14) is
%   meaningful for a given fitted (sub)spectrum.
%
%   Lac+ is only reported for difference spectra of edited experiments
%   that co-edit lactate, i.e. a difference spectrum 'diffK' whose K-th
%   editing target is GSH (or Lac). Examples:
%       GSH-edited MEGA-PRESS                diff1           -> true
%       GABA/GSH-edited HERMES / HERCULES    diff2           -> true
%       GABA-edited MEGA-PRESS               diff1           -> false
%       any experiment                       A / sum / B ... -> false
%       unedited                             A               -> false
%
%   USAGE:
%       tf = osp_isLacPlusSpectrum(specName, editTarget)
%
%   INPUTS:
%       specName    = name of the fitted spectrum, e.g. 'A', 'diff1', 'sum'
%       editTarget  = editing target(s), char or cell array of char, in
%                     the order matching diff1, diff2, ... (as stored in
%                     MRSCont.opts.editTarget or the processed struct's
%                     .target field)
%
%   OUTPUTS:
%       tf          = logical scalar
%
%   AUTHOR:
%       Dr. Georg Oeltzschner (Johns Hopkins University, 2026-12-01)

% Edit targets that co-edit lactate in the corresponding difference spectrum
LAC_COEDITING_TARGETS = {'GSH', 'Lac'};

tf = false;

if nargin < 2 || isempty(specName) || isempty(editTarget)
    return
end
if iscell(specName)
    specName = specName{1};
end
if ~ischar(specName) && ~isstring(specName)
    return
end

% Only difference spectra 'diffK' qualify
tok = regexp(char(specName), '^diff(\d+)$', 'tokens', 'once');
if isempty(tok)
    return
end
diffIdx = str2double(tok{1});

% Normalize the edit targets to a cell array of char
if ischar(editTarget) || isstring(editTarget)
    editTarget = cellstr(editTarget);
end
if ~iscell(editTarget)
    return
end
editTarget = editTarget(:);
if diffIdx < 1 || diffIdx > numel(editTarget) || ~ischar(editTarget{diffIdx})
    return
end

tf = any(strcmpi(editTarget{diffIdx}, LAC_COEDITING_TARGETS));

end
