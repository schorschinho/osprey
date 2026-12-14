function obj = calculateCombinedCRLB(obj, invFisher, xk, metaboliteNames, parametrizations)
%%  [obj] = calculateCombinedCRLB(jacobian, metaboliteNames, parametrizations)
%   This method calculates the CRLBs of metabolite combinations inthe OspreyFitObj 
%
%   USAGE:
%       [obj] = calculateCombinedCRLB(obj,jac, metaboliteNames, parametrizations)
%
%   INPUTS:
%       invFisher   = inverse fisher matrix
%       xk          = final parameter vector
%       metaboliteNames  = metabolites in model
%       parametrizations  = struct with parametrizations in xk vector
%       
%   OUTPUTS:
%       obj       = OspreyFitObj with updated parametrizations.
%
%   AUTHOR:
%       Dr. Helge Zoellner (Johns Hopkins University, 2023-03-07)
%       hzoelln2@jhmi.edu
%
%   CREDITS:
%       This code is based on numerous functions from the FID-A toolbox by
%       Dr. Jamie Near (McGill University)
%       https://github.com/CIC-methods/FID-A
%       Simpson et al., Magn Reson Med 77:23-33 (2017)

%% 0. Set names cell arrays and houskeeping
step            = obj.step;                                                                     % Get step counter
typicalMetaboliteCombinations = {'NAA','NAAG';...                               %tNAA
                                 'GPC','PCh';...                                %tCho
                                 'Cr','PCr';...                                 %tCr
                                 'Glu','Gln';...                                %Glx
                                 'EA','PE';...                                  %tEA
                                 'GABA','MM3co';...                             %GABA+
                                 'GABA', 'MM3to2';...                           %GABA+
                                 'NAA_Acetyl_only','NAAG_Acetyl_only';...       %tNAA_Acetyl
                                 'Cr_methyl_only','PCr_ch3_only';...            %tCr_methyl
                                 'Cr_methylene_only','PCr_ch2nhnh_only';...     %tCr_methylene
                                 'GPC_pCh2_only','PCh_trimethyl_only';...       %tCho_methyl
                                 'Lac', 'MM14'};                                %Lac+

MetaboliteCombinationNames = {'tNAA','tCho','tCr','Glx','tEA','GABA+','GABA+','tNAA_Acetyl','tCr_methyl','tCr_methylene','tCho_methyl','Lac+'};

% Lac+ (Lac + co-edited MM14) is only meaningful in Lac-co-editing
% difference spectra (e.g. GSH-edited MEGA diff1, HERMES/HERCULES diff2)
if isfield(obj.Data, 'target')
    editTarget = obj.Data.target;
else
    editTarget = {};
end
if ~osp_isLacPlusSpectrum(obj.Data.spec_name, editTarget)
    idx_LacPlus = strcmp(MetaboliteCombinationNames, 'Lac+');
    MetaboliteCombinationNames(idx_LacPlus) = [];
    typicalMetaboliteCombinations(idx_LacPlus,:) = [];
end


if ~strcmp(obj.Options{step}.parametrizations.metAmpl.type,'dynamic')
    nPars = 1;
    pos = 1;
else
    pos = find(contains(parametrizations.metAmpl.parameterNames,'Ampl'));   % For dynamic models we need to identify the reparameterized amplitude parameter position
    if isempty(pos)
        pos = 1;
    end
    nPars = length(parametrizations.metAmpl.parameterNames);
end
BMAT = zeros(size(invFisher,1),nPars*length(metaboliteNames));                          % Some LCModel nostalgia 
ll = 1;
if ~isempty(parametrizations.metAmpl.gr)                                                % Update according to group variables
    idx_BMAT = reshape(parametrizations.metAmpl.gr.idx_repar,[nPars length(metaboliteNames)]);
    for kk = 1:length(metaboliteNames)
       BMAT(parametrizations.metAmpl.start+idx_BMAT(1,kk)-1,ll)=1;
       ll = ll + nPars;
    end
else
    for kk = parametrizations.metAmpl.start+(pos-1):1:parametrizations.metAmpl.end
       BMAT(kk,ll)=1;
       ll = ll + nPars;
    end
end

%% 1. Get metabolite index, update Jacobian, update amplitude estimates
AddedMetaboliteCombinations = 0;
NamesToDelete = [];
for mm = 1 : length(MetaboliteCombinationNames)
    idx_1 = find(strcmp(metaboliteNames,typicalMetaboliteCombinations{mm,1}));
    idx_2 = find(strcmp(metaboliteNames,typicalMetaboliteCombinations{mm,2}));
    % Combinations normally need both components; Lac+ is also reported if
    % only one of Lac / MM14 is in the model (Lac+ is then that component)
    if strcmp(MetaboliteCombinationNames{mm}, 'Lac+')
        isValidCombination = ~isempty(idx_1) || ~isempty(idx_2);
    else
        isValidCombination = ~isempty(idx_1) && ~isempty(idx_2);
    end
    if  isValidCombination
        idx = [idx_1(:); idx_2(:)]';                                    % indices of the components present
        AddedMetaboliteCombinations = AddedMetaboliteCombinations + 1;
        if ~strcmp(obj.Options{step}.parametrizations.metAmpl.type,'dynamic') && ...
           ~(strcmp(obj.Options{step}.parametrizations.metAmpl.type,'free') && ...
              size(obj.Data.fids,2)> 1)
            idx = idx - 1;
        else
            if ~(strcmp(obj.Options{step}.parametrizations.metAmpl.type,'free') && ...
              size(obj.Data.fids,2)> 1)
                idx = nPars*idx-nPars;
            else
                nPars = size(obj.Data.fids,2);
                idx = nPars*idx-nPars;
            end
        end
        if isempty(parametrizations.metAmpl.gr)
             idx = parametrizations.metAmpl.start + idx;
        else
            idx = parametrizations.metAmpl.start + parametrizations.metAmpl.gr.idx_repar(idx);
        end
        BMAT(idx,end+1)=1;
        if strcmp(obj.Options{step}.parametrizations.metAmpl.type,'free')
           if size(obj.Data.fids,2)> 1
               for secDim = 2 : size(obj.Data.fids,2)
                   idx = idx + 1;
                   BMAT(idx,end+1)=1;
               end
           end
        end
    else
        NamesToDelete(end+1) = mm;
    end
    
end
MetaboliteCombinationNames(NamesToDelete) = [];


%% 2. Calculate CRLB
if size(BMAT,2) > length(metaboliteNames)*nPars         % added new combinations 
    combinations = xk * BMAT;                           % build combinations of amplitude parameters
    DAPOSI = BMAT' * invFisher *BMAT;                   % multiply with inverse fisher matrix
    crlbs = sqrt(diag(DAPOSI));                         % get raw CRLBs values
    obj.Model{step}.Combined.rawCRLB.metAmpl = crlbs(end-AddedMetaboliteCombinations+1:end);  % Raw CRLBs for combined amplitudes 
    obj.Model{step}.Combined.parsOut.metAmpl = combinations;
    relativeCRLB= (crlbs ./ combinations') * 100; % Relative CRLBs for combined amplitudes
    if nPars > 1
        if ~(strcmp(obj.Options{step}.parametrizations.metAmpl.type,'free') && ...
              size(obj.Data.fids,2)> 1) 
            relativeCRLB = cat(1,relativeCRLB(pos:nPars:end-AddedMetaboliteCombinations),relativeCRLB(end-AddedMetaboliteCombinations+1:end));
        else
            relativeCRLB = reshape(relativeCRLB,[nPars, length(metaboliteNames) + AddedMetaboliteCombinations]);
        end
    end
    try
        obj.Model{step}.CRLB = array2table(relativeCRLB','VariableNames',[metaboliteNames MetaboliteCombinationNames(1:AddedMetaboliteCombinations)]'); % Save table with basis function names and relative CRLBs
    catch
        try
            obj.Model{step}.CRLB = array2table(relativeCRLB,'VariableNames',[metaboliteNames MetaboliteCombinationNames(1:AddedMetaboliteCombinations)]');
        catch
        end
    end  
end
end
