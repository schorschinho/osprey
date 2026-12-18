function lim = osp_quantLimits(MRSCont, modelName, fallback)
%% lim = osp_quantLimits(MRSCont, modelName, fallback)
%   Number of extra-dimension (x), sub-spectrum (y) and basis-set (z)
%   entries of one quantification result, i.e. the limits of the Y/Z/X
%   navigation arrows on the Quantify tab.
%
%   The Quantify tab indexes MRSCont.quantify.names.(modelName) as
%   {basis, spectrum, experiment, modelPick}. Taking the limits from that
%   array (rather than from the fit results of 'metab') keeps them correct
%   for the displayed quantification.
%
%   USAGE:
%       lim = osp_quantLimits(MRSCont, modelName, fallback);
%
%   INPUTS:
%       MRSCont   = Osprey data container
%       modelName = field of MRSCont.quantify.names, e.g. 'metab'
%       fallback  = [nX nY nZ] returned if the array is not available
%
%   OUTPUT:
%       lim       = [nX nY nZ]

    lim = fallback;
    try
        qn = MRSCont.quantify.names.(modelName);
        if iscell(qn)
            lim = [size(qn,3) size(qn,2) size(qn,1)];
        end
    catch
        % keep the fallback
    end
end
