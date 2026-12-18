function outputFile = osp_fitPDFName(MRSCont, style, basis, kk, spec, expIdx, modelPick, step)
%% osp_fitPDFName
%   Builds the PDF file name of an Osprey_gLCM fit figure. Used by both the
%   batch export (osp_plotModule) and the GUI print button (osp_onPrint) so
%   that the names always derive from the result that is actually plotted.
%
%   USAGE:
%       outputFile = osp_fitPDFName(MRSCont, style, basis, kk, spec, expIdx, modelPick, step)
%
%   INPUT:      MRSCont   = Osprey data container
%               style     = 'metab', 'mm', 'ref' or 'w'
%               basis     = basis set index (dim 1 of metab results)
%               kk        = dataset index
%               spec      = spectrum index (dim 3 of metab results)
%               expIdx       = extra-dimension index (dim 4)
%               modelPick = model procedure index (dim 5)
%               step      = (optional) model step; appended only if given
%
%   OUTPUT:     outputFile = '<file>_OspreyFit_<spec_name>[_<style>]_model<N>[_exp<E>][_step<S>].pdf'
%               _model/_exp are only added when more than one exists.
%
%   HISTORY:
%       2026-12-14: First version of the code.

if nargin < 8, step = []; end

res = MRSCont.fit.results.(style);
nExp = 1;
if strcmp(style, 'metab')
    % Experiments are either fitted separately (dim 4) or modelled jointly
    % along the indirect dimension ('paraIndirect'), then 'expIdx' is the
    % displayed column of the one fit stored at index 1.
    obj  = res{basis, kk, spec, min(expIdx, size(res,4)), modelPick};
    nExp = size(res,4);
    if nExp == 1 && isfield(obj.Options{1,end}, 'paraIndirect')
        nExp = size(obj.Data.fids, 2);
    end
else
    obj = res{1, kk};
end

% Spectrum name of the result that is plotted
specName = obj.Data.spec_name;
if iscell(specName), specName = specName{1}; end
if ~strcmp(style, 'metab') && ~strcmp(style, specName)
    specName = [style '_' specName];
end

% Dataset file stem (file lists may be [scans x datasets])
list = MRSCont.files;
if size(list,1) > 1 && size(list,2) > 1
    file = list{1, kk};
else
    file = list{kk};
end
if iscell(file), file = file{1}; end
[~, stem, ~] = fileparts(file);

outputFile = [stem '_OspreyFit_' specName];
if strcmp(style, 'metab')
    if size(res,1) > 1
        outputFile = [outputFile '_basis' num2str(basis)];
    end
    if size(res,5) > 1
        outputFile = [outputFile '_model' num2str(modelPick)];
    end
    if nExp > 1
        outputFile = [outputFile '_exp' num2str(expIdx)];
    end
end
if ~isempty(step)
    outputFile = [outputFile '_step' num2str(step)];
end
outputFile = [outputFile '.pdf'];
end
