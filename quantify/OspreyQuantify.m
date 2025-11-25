function [MRSCont] = OspreyQuantify(MRSCont)
%% [MRSCont] = OspreyQuantify(MRSCont)
%   This function transforms the raw amplitude parameters determined during
%   OspreyFit into quantitative estimates of metabolite levels.
%
%   By default, OspreyQuantify will report tCr ratios for all metabolites.
%   These values will not undergo any further correction for tissue
%   content, or relaxation.
%
%   If some sort of unsuppressed data has been provided, OspreyQuantify will
%   calculate concentration estimates in institutional units. These values
%   will have varying degrees of corrections and assumptions.
%
%   USAGE:
%       MRSCont = OspreyQuantify(MRSCont);
%
%   INPUTS:
%       MRSCont     = Osprey MRS data container.
%
%   OUTPUTS:
%       MRSCont     = Osprey MRS data container.
%
%   AUTHOR:
%       Dr. Georg Oeltzschner (Johns Hopkins University, 2019-10-09)
%       goeltzs1@jhmi.edu
%
%   CREDITS:
%       This code is based on numerous functions from the FID-A toolbox by
%       Dr. Jamie Near (McGill University)
%       https://github.com/CIC-methods/FID-A
%       Simpson et al., Magn Reson Med 77:23-33 (2017)
%
%   HISTORY:
%       2019-10-09: First version of the code.
%       2019-10-22: HZ added tables.

outputFolder = MRSCont.outputFolder;
diary(fullfile(outputFolder, 'LogFile.txt'));

% Checking for version, toolbox, and previously run modules
[~,MRSCont.ver.CheckOsp ] = osp_CheckRunPreviousModule(MRSCont, 'OspreyQuantify');


%%% 0. CHECK WHICH QUANTIFICATIONS CAN BE DONE %%%
% tCr ratios can always be calculated (unless the unlikely case that Cr is
% not in the basis set, a case we'll omit for now).
qtfyCr = 1;

% Check which types of metabolite data are available
if ~strcmp(MRSCont.opts.fit.method, 'LCModel') && ~strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    ModelsFitted = 1;
    SubSpectraFitted = size(MRSCont.fit.results.metab.fitParams,3);
    BasisSetsFitted  = size(MRSCont.fit.results.metab.fitParams,1);
    ExperimentsFitted = 1;
elseif strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    ModelsFitted = size(MRSCont.fit.results.metab,5);
    SubSpectraFitted = size(MRSCont.fit.results.metab,3);
    BasisSetsFitted = size(MRSCont.fit.results.metab,1);
    ExperimentsFitted = size(MRSCont.fit.results.metab,4);
elseif strcmp(MRSCont.opts.fit.method, 'LCModel')
    ModelsFitted = 1;
    SubSpectraFitted = size(MRSCont.fit.results.metab.fitParams,3);
    BasisSetsFitted  = size(MRSCont.fit.results.metab.fitParams,1);
    ExperimentsFitted = 1;
else % should not be reached
    ModelsFitted = 1;
    SubSpectraFitted = 1;
    BasisSetsFitted = 1;
    ExperimentsFitted = 1;
end



% Check which types of water data are available
if [MRSCont.flags.hasRef MRSCont.flags.hasWater] == [1 1]
    % If both water reference and short-TE water data have been
    % provided, use the one with shorter echo time.
    qtfyH2O     = 1;
    waterType   = 'w';
elseif [MRSCont.flags.hasRef MRSCont.flags.hasWater] == [1 0]
    % If only one type of water data has been provided, use it.
    qtfyH2O     = 1;
    waterType   = 'ref';
elseif [MRSCont.flags.hasRef MRSCont.flags.hasWater] == [0 1]
    % If only one type of water data has been provided, use it.
    qtfyH2O     = 1;
    waterType   = 'w';
elseif [MRSCont.flags.hasRef MRSCont.flags.hasWater] == [0 0]
    % If no water ref has been provided, only tCr ratios can be
    % provided.
    qtfyH2O     = 0;
end

% Get the fieldstrength for proper relaxation correction
if qtfyH2O
    Bo = MRSCont.raw{1}.Bo;
    if (Bo >= 2.8 && Bo < 3.1)
        Bo = '3T';
    else
        Bo = '7T';
    end
end

% Check whether segmentation has been run, and whether tissue parameters
% exist. In that case, we can do CSF correction, and full tissue
% correction.
if qtfyH2O == 1 && MRSCont.flags.didSeg && isfield(MRSCont.seg, 'tissue')
    qtfyCSF     = 1;
    qtfyTiss    = 1;
else
    qtfyCSF     = 0;
    qtfyTiss    = 0;
end

% Check whether tissue correction is available and whether GABA-edited
% MEGA-PRESS has been run. In this case, we can apply the alpha correction
% (Harris et al, J Magn Reson Imaging 42:1431-40 (2015)).
if qtfyTiss == 1
    qtfyAlpha   = 1;
else
    if qtfyTiss == 1
        qtfyAlpha   = 1;
    else
        qtfyAlpha   = 0;
    end
end

warning('off','all');

% Set up saving location
saveDestination = fullfile(MRSCont.outputFolder, 'QuantifyResults');
if ~exist(saveDestination,'dir')
    mkdir(saveDestination);
end

% Handle path to Atlas-based resources for relaxation correction
if isfield(MRSCont.opts, 'quantify') && isfield(MRSCont.opts.quantify, 'RelaxationAtlas') && MRSCont.opts.quantify.RelaxationAtlas && ~(ismcc || isdeployed)
    AtlasPath = fileparts(which('quantify/atlas/AtlasLookUpTable.mat'));
elseif isfield(MRSCont.opts, 'quantify') && isfield(MRSCont.opts.quantify, 'RelaxationAtlas') && MRSCont.opts.quantify.RelaxationAtlas && (ismcc || isdeployed)
    AtlasPath  = spm_select(1,'dir','Select the folder that contains the relaxometry atlas resources ("quantify/atlas")',{},pwd);
end

% Add combinations of metabolites to the basisset
for ex = 1 : ExperimentsFitted
    for ss = 1 : SubSpectraFitted
        if ~strcmp(MRSCont.opts.fit.method, 'LCModel') && ~strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
            for mm = 1 : BasisSetsFitted
                if ~isempty(MRSCont.fit.resBasisSet.metab.(MRSCont.info.metab.unique_ndatapoint_spectralwidth{1}){mm,1,ss})
                    if ~iscell(MRSCont.fit.results) %Is SVS
                        MRSCont.quantify.names.metab{mm,ss} = MRSCont.fit.resBasisSet.metab.(MRSCont.info.metab.unique_ndatapoint_spectralwidth{1}){mm,1,ss}.name;
                        MRSCont.quantify.names.SubSpectra{mm,ss} = MRSCont.fit.resBasisSet.metab.(MRSCont.info.metab.unique_ndatapoint_spectralwidth{1}){mm,1,ss}.names{1};
                    else %Is DualVoxel
                        MRSCont.quantify.names.metab{mm,ss} = MRSCont.fit.resBasisSet{1,1}.metab.(MRSCont.info.metab.unique_ndatapoint_spectralwidth{1}){mm,1,ss}.name;
                        MRSCont.quantify.names.SubSpectra{mm,ss} = MRSCont.fit.resBasisSet{1,1}.metab.(MRSCont.info.metab.unique_ndatapoint_spectralwidth{1}){mm,1,ss}.names{1};
                    end
                end
            end
        else if strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM') % For the new gLCM
                for ms = 1 : ModelsFitted
                    for mm = 1 : BasisSetsFitted
                        obj = MRSCont.fit.results.metab{mm, 1, ss, ex, ms};
                        basisSet = obj.BasisSets;
                        MRSCont.quantify.names.metab{mm,ss, ex, ms} = basisSet.names(:, logical(basisSet.includeInFit(obj.step,:)));
                        MRSCont.quantify.names.SubSpectra{mm, ss, ex, ms} = obj.Data.spec_name;
                    end
                end
        else

                MRSCont.quantify.names.metab{1,ss} = MRSCont.fit.results.metab.fitParams{1, 1, ss}.name;
                common_LCModelNames = {'PCh_GPC','Cr_PCr','NAA_NAAG','Glu_Gln','GABA_MM30','GABA_MM09'};
                Osprey_Names = {'tCho','tCr','tNAA','Glx','GABAplus','GABAplus'};
                for nn = 1 : length(common_LCModelNames)
                    idx  = find(strcmp(MRSCont.quantify.names.metab{1,ss},common_LCModelNames{nn}));
                    if ~isempty(idx)
                        MRSCont.quantify.names.metab{1,ss}{idx} = Osprey_Names{nn};
                    end
                end
                if ss == 1
                MRSCont.quantify.names.SubSpectra{1,ss} = MRSCont.processed.metab{1, 1}.names{1};
                else
                    MRSCont.quantify.names.SubSpectra{1,ss} = MRSCont.processed.metab{1, 1}.names{3};
                end
            end
        end
    end
end

if ~strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    for ex = 1 : ExperimentsFitted
        for ss = 1 : SubSpectraFitted
            for kk = 1:MRSCont.nDatasets(1)
                for mm = 1 : BasisSetsFitted
                    if ~isempty(MRSCont.quantify.names.metab{mm,ss,ex})
                        if  ~iscell(MRSCont.fit.results) %Is SVS %Is SVS
                            MRSCont.quantify.amplMets{mm,kk,ss}.metab = MRSCont.fit.results.metab.fitParams{mm,kk,ss}.ampl;
                        end
                    end
                end
            end
        end
    end
else
    for ms = 1 : ModelsFitted
        for ex = 1 : ExperimentsFitted
            for ss = 1 : SubSpectraFitted
                for kk = 1:MRSCont.nDatasets(1)
                    for mm = 1 : BasisSetsFitted
                        if ~isempty(MRSCont.quantify.names.metab{mm,ss,ex})
                                MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab = MRSCont.fit.results.metab{mm,kk,ss,ex,ms}.Model{MRSCont.fit.results.metab{mm,kk,ss,ex,ms}.step}.parsOut.metAmpl(1,:)';
                                % Keep the CRLB table for now - it is aligned to
                                % the metabolite names (incl. combinations) by
                                % name after addMetabComb (see below)
                                CRLBtables{mm,kk,ss,ex,ms} = MRSCont.fit.results.metab{mm,kk,ss,ex,ms}.Model{MRSCont.fit.results.metab{mm,kk,ss,ex,ms}.step}.CRLB;
                        end
                    end
                end
            end
        end
    end
end

if strcmp(MRSCont.opts.fit.method, 'LCModel')
    for ss = 1 : SubSpectraFitted
        for kk = 1:MRSCont.nDatasets(1)
            if  ~iscell(MRSCont.fit.results) %Is SVS %Is SVS
                MRSCont.quantify.CRLB{1,kk,ss}.metab = MRSCont.fit.results.metab.fitParams{1,kk,ss}.CRLB';

                if qtfyH2O
                    MRSCont.quantify.h2oarea{1,kk,ss}.metab = MRSCont.fit.results.metab.fitParams{1,kk,ss}.h2oarea;
                end
            else %Is DualVoxel
                MRSCont.quantify.CRLB{kk}.metab(:,1) = MRSCont.fit.results{1}.metab.fitParams{1,kk,ss}.CRLB';
                MRSCont.quantify.CRLB{kk}.metab(:,2) = MRSCont.fit.results{2}.metab.fitParams{1,kk,ss}.CRLB';

                if qtfyH2O
                    MRSCont.quantify.h2oarea{kk}.metab(:,1) = MRSCont.fit.results{1}.metab.fitParams{1,kk,ss}.h2oarea;
                    MRSCont.quantify.h2oarea{kk}.metab(:,2) = MRSCont.fit.results{2}.metab.fitParams{1,kk,ss}.h2oarea;
                end
            end
        end
    end
    % LCModel computes Lac+ itself (CHCOMB 'Lac+MM14', see
    % osp_fitInitialise); rename it, or drop it where it is not meaningful
    MRSCont = handleLCModelLacPlus(MRSCont,SubSpectraFitted);
end

MRSCont = addMetabComb(MRSCont,SubSpectraFitted,BasisSetsFitted,ExperimentsFitted,ModelsFitted);

% Align the gLCM CRLBs with the final metabolite names by name. The fit
% object appends metabolite combinations to its CRLB table in its own
% order, which differs from the order addMetabComb uses, so a positional
% mapping would mislabel the combined CRLBs (e.g. Glx/tCho/tCr).
if strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    for ms = 1 : ModelsFitted
        for ex = 1 : ExperimentsFitted
            for ss = 1 : SubSpectraFitted
                for kk = 1:MRSCont.nDatasets(1)
                    for mm = 1 : BasisSetsFitted
                        if ~isempty(MRSCont.quantify.names.metab{mm,ss,ex})
                            MRSCont.quantify.CRLB{mm,kk,ss,ex,ms}.metab = alignCRLBToNames(CRLBtables{mm,kk,ss,ex,ms}, MRSCont.quantify.names.metab{mm,ss,ex,ms});
                        end
                    end
                end
            end
        end
    end
    clear CRLBtables
end

%% Process dynamic fitting
% For now this is only including amplitude results
if strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    for ex = 1 : ExperimentsFitted
        for ss = 1 : SubSpectraFitted
            for kk = 1:MRSCont.nDatasets(1)
                for mm = 1 : BasisSetsFitted
                    for ms = 1 : ModelsFitted
                        if isfield(MRSCont.fit.results.metab{mm,kk,ss,ex,ms}.Options{MRSCont.fit.results.metab{1}.step}.parametrizations.metAmpl,'parameterNames')
                            parameterNames = MRSCont.fit.results.metab{mm,kk,ss,ex,ms}.Options{MRSCont.fit.results.metab{1}.step}.parametrizations.metAmpl.parameterNames;
                            for ind  = 1 : length(parameterNames)
                                MRSCont.quantify.indirect{mm,kk,ss,ex,ms}.(parameterNames{ind})= MRSCont.fit.results.metab{mm,kk,ss,ex,ms}.Model{MRSCont.fit.results.metab{kk}.step}.parsOut.metAmplReparametrization.(parameterNames{ind})';
                            end
                        else
                            MRSCont.quantify.indirect{mm,kk,ss,ex,ms} =[];
                        end
                    end
                end
            end
        end
    end
end
%% Loop over all datasets
QuantifyTime = tic;
if MRSCont.flags.isGUI && isfield(MRSCont.flags,'inProgress')
    progressText = MRSCont.flags.inProgress;
else
    progressText = '';
end
fprintf('\n');
if MRSCont.flags.isGUI && isfield(MRSCont.flags,'inProgress')
    progressText = MRSCont.flags.inProgress;
end
for kk = 1:MRSCont.nDatasets(1)
    [~] = printLog('OspreyQuant',kk,1,MRSCont.nDatasets,progressText,MRSCont.flags.isGUI ,MRSCont.flags.isMRSI);

    %%% 1. GET BASIS SET AND FIT AMPLITUDES %%%
    metsName = MRSCont.quantify.names; % just for the names
    amplMets = MRSCont.quantify.amplMets(:,kk,:,:,:);


    %%% 2. GET CREATINE RATIOS %%%
    % We can always do this, but let's use the flag just to be safe:
    if qtfyCr

        % Extract metabolite amplitudes from fit
        tCrRatios = quantCr(metsName, amplMets);

        % Save back to Osprey data container
        for ex = 1 : ExperimentsFitted
            for ss = 1 :SubSpectraFitted
                for mm = 1 :BasisSetsFitted
                    for ms = 1 : ModelsFitted
                        if ~isempty( tCrRatios{mm,ss})
                            MRSCont.quantify.metab.tCr{mm,kk,ss,ex,ms}  = tCrRatios{mm,ss,ex,ms}.metab;
                        end
                    end
                end
            end
        end
    end


    %%% 3. GET WATER-SCALED, TISSUE-UNCORRECTED RATIOS %%%
    if qtfyH2O
        for ex = 1 : ExperimentsFitted
            if ~strcmp(MRSCont.opts.fit.method, 'LCModel') && ~strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
                if  ~iscell(MRSCont.fit.results) %Is SVS %Is SVS
                    amplWater = MRSCont.fit.results.(waterType).fitParams{kk}.ampl;
                else %Is DualVoxel
                    amplWater(:,1) = MRSCont.fit.results{1}.(waterType).fitParams{kk}.ampl;
                    amplWater(:,2) = MRSCont.fit.results{2}.(waterType).fitParams{kk}.ampl;
                end
            else if strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
                    if size(MRSCont.fit.results.(waterType){1,kk,1,ex}.Model{1}.parsOut.metAmpl,1) == 1
                        amplWater(ex) = MRSCont.fit.results.(waterType){1,kk,1,ex}.Model{1}.parsOut.metAmpl;
                    else
                        amplWater(ex) = MRSCont.fit.results.(waterType){1,kk,1,ex}.Model{1}.parsOut.metAmpl(ex);
                    end
            else

                    % Get WCONC, ATTMET, and ATTH2O from control file
                LCMparam = osp_readlcm_control(MRSCont.opts.fit.lcmodel.controlfileA{kk});
                if isfield(LCMparam, 'WCONC') || isfield(LCMparam, 'wconc') % User-supplied WCONC
                    try
                        amplWater = str2double(LCMparam.WCONC);
                    catch
                        amplWater = str2double(LCMparam.wconc);
                    end
            else
                    amplWater = 35880; %LCModel default WCONC assumes pure WM
                    end

                if isfield(LCMparam, 'ATTMET') ||  isfield(LCMparam, 'attmet')% User-supplied ATTMET
                    try
                        amplWater = amplWater * str2double(LCMparam.ATTMET);
                    catch
                        amplWater = amplWater * str2double(LCMparam.attmet);
                    end
            else
                    %Do nothing as LCModel default ATTMET is 1
                end

                if isfield(LCMparam, 'ATTH2O') || isfield(LCMparam, 'atth2o')  % User-supplied ATTH2O
                    try
                        amplWater = amplWater / str2double(LCMparam.ATTH2O);
                    catch
                        amplWater = amplWater / str2double(LCMparam.atth2o);
                    end
                else
                    amplWater = amplWater / 0.7; %LCModel default ATTH2O is 0.7
                end
            end
            end

            % Get repetition times
            metsTR  = MRSCont.processed.metab{kk}.tr(ex) * 1e-3;
            waterTR = MRSCont.processed.(waterType){kk}.tr(ex) * 1e-3;
            % Get echo times
            metsTE  = MRSCont.processed.metab{kk}.te(ex) * 1e-3;
            waterTE = MRSCont.processed.(waterType){kk}.te(ex) * 1e-3;
            % Calculate water-scaled, but not tissue-corrected metabolite levels
            rawWaterScaled = quantH2O(metsName, amplMets, amplWater(ex), metsTR, waterTR, metsTE, waterTE,Bo);

            % Save back to Osprey data container
            for ms = 1:ModelsFitted
                for ss = 1 :SubSpectraFitted
                    for mm = 1 :BasisSetsFitted
                        if ~isempty( rawWaterScaled{mm,ss})
                            MRSCont.quantify.metab.rawWaterScaled{mm,kk,ss,ex,ms} = rawWaterScaled{mm,ss,ex,ms}.metab;
                        end
                    end
                end
            end
        end
    end


    %%% 4. GET CSF CORRECTION %%%
    if qtfyCSF

        % Apply CSF correction
        fCSF = MRSCont.seg.tissue.fCSF(kk,:);
        CSFWaterScaled = quantCSF(rawWaterScaled, fCSF,SubSpectraFitted);

        % Save back to Osprey data container
        for ms = 1:ModelsFitted
            for ex = 1 : ExperimentsFitted
                for ss = 1 :SubSpectraFitted
                    for mm = 1 :BasisSetsFitted
                        if ~isempty( CSFWaterScaled{mm,ss})
                            MRSCont.quantify.metab.CSFWaterScaled{mm,kk,ss,ex,ms} = CSFWaterScaled{mm,ss,ex,ms}.metab;
                        end
                    end
                end
            end
        end
    end


    %%% 5. GET TISSUE CORRECTION %%%
    if qtfyTiss

        % Apply tissue correction
        fGM = MRSCont.seg.tissue.fGM(kk,:);
        fWM = MRSCont.seg.tissue.fWM(kk,:);

        if ~isfield(MRSCont.opts,'quantify') || ~isfield(MRSCont.opts.quantify, 'RelaxationAtlas') || ~MRSCont.opts.quantify.RelaxationAtlas
            TissCorrWaterScaled = quantTiss(metsName, amplMets, amplWater, metsTR, waterTR, metsTE, waterTE, fGM, fWM, fCSF,Bo);
            % Save back to Osprey data container
            for ms = 1 : ModelsFitted
                for ex = 1 : ExperimentsFitted
                    for ss = 1 :SubSpectraFitted
                        for mm = 1 :BasisSetsFitted
                            if ~isempty( TissCorrWaterScaled{mm,ss})
                                MRSCont.quantify.metab.TissCorrWaterScaled{mm,kk,ss,ex,ms} = TissCorrWaterScaled{mm,ss,ex,ms}.metab;
                            end
                        end
                    end
                end
            end
        else % Use relaxation atlas for region- (& age-)specifc water relaxation reference values
            if isfield(MRSCont.opts.quantify, 'RelaxationAtlas') && MRSCont.opts.quantify.RelaxationAtlas
                if isfield(MRSCont.opts.quantify, 'RelaxationAtlasAge') && MRSCont.opts.quantify.RelaxationAtlasAge % If age-dependent correction enabled, do it
                    if MRSCont.flags.hasStatfile % Load statfile:
                        statFile = readtable(MRSCont.file_stat, 'Delimiter', ',','ReadVariableNames',1); % Load CSV input
                        name = statFile.Properties.VariableNames;
                        if ~any(matches(name,{'age'})) % Check 'age' is present
                            error('No "age" column in the stat file. This is required for using the age-dependent atlas!');
                        else
                            Age = statFile.age(kk);
                        end
                    else
                        error('Missing stat file!')
                    end
                else % If age-dependent correction not enabled, then make dummy variables:
                    Age = [];
                    MRSCont.opts.quantify.RelaxationAtlasAge = 0;
                end

                % Run correction:
                [TissCorrWaterScaled,AtlasRelax] = quantTissAtlas(metsName, amplMets, amplWater, metsTR, waterTR, metsTE, waterTE, fGM, fWM, fCSF,Bo, MRSCont.coreg.vol_mask{kk}.fname,AtlasPath,Age,MRSCont.opts.quantify.RelaxationAtlasAge);

                for ss = 1 :SubSpectraFitted
                    for mm = 1 :BasisSetsFitted
                        if ~isempty( TissCorrWaterScaled{mm,ss})
                            MRSCont.quantify.metab.TissCorrWaterScaled{mm,kk,ss} = TissCorrWaterScaled{mm,ss}.metab;
                        end
                    end
                end
                MRSCont.quantify.metab.AtlasT1T2(kk,1:4) = AtlasRelax; % Save relaxation times (per dataset) back in the container [T1_GM T1_WM T2_GM T2_WM]
            end
        end
    end

    %%% 6. GET ALPHA CORRECTION (THIS IS FOR GABA ONLY AT THIS POINT) %%%
    if qtfyAlpha

        % For now, this is done for GABA only; however, the principle
        % could be extended to other metabolites, as long as we have some
        % form of prior knowledge about their concentrations in GM and WM.
        fGM = MRSCont.seg.tissue.fGM;
        fWM = MRSCont.seg.tissue.fWM;

        % We don't want to remove excluded subjects from the alpah
        % correction.
        %         if isfield(MRSCont,'exclude')
        %             fGM(MRSCont.exclude) = nan;
        %             fWM(MRSCont.exclude) = nan;
        %         end
        % Calculate mean WM/GM fractions
        meanfGM = mean(MRSCont.seg.tissue.fGM,1); % average GM fraction across datasets
        meanfWM = mean(MRSCont.seg.tissue.fWM,1); % average WM fraction across datasets
        [AlphaCorrWaterScaled, AlphaCorrWaterScaledGroupNormed] = quantAlpha(metsName,amplMets, amplWater, metsTR, waterTR, metsTE, waterTE, fGM, fWM, fCSF, meanfGM, meanfWM,MRSCont.opts.fit.coMM3,Bo);

        % Save back to Osprey data container
        for ms = 1 : ModelsFitted
            for ex = 1 : ExperimentsFitted
                for ss = 1 :SubSpectraFitted
                    for mm = 1 :BasisSetsFitted
                        MRSCont.quantify.metab.AlphaCorrWaterScaled{mm,kk,ss,ex,ms} = AlphaCorrWaterScaled{mm,ss,ex,ms};
                        MRSCont.quantify.metab.AlphaCorrWaterScaledGroupNormed{mm,kk,ss,ex,ms} = AlphaCorrWaterScaledGroupNormed{mm,ss,ex,ms};
                    end
                end
            end
        end
    end
end
time = toc(QuantifyTime);
[~] = printLog('done',time,1,MRSCont.nDatasets,progressText,MRSCont.flags.isGUI ,MRSCont.flags.isMRSI);
MRSCont.runtime.Quantify = time;
%% Create tables
% Set up readable tables for each quantification.
[MRSCont] = osp_createTable(MRSCont,'amplMets');
if qtfyCr
    [MRSCont] = osp_createTable(MRSCont,'tCr');
end
if qtfyH2O
    [MRSCont] = osp_createTable(MRSCont,'rawWaterScaled');
end
if qtfyCSF
    [MRSCont] = osp_createTable(MRSCont,'CSFWaterScaled');
end
if qtfyTiss
    [MRSCont] = osp_createTable(MRSCont,'TissCorrWaterScaled');
end
if qtfyAlpha
    [MRSCont] = osp_createTable(MRSCont,'AlphaCorrWaterScaled');
    [MRSCont] = osp_createTable(MRSCont,'AlphaCorrWaterScaledGroupNormed');
end
%Generate tables from LCModel specific outputs
if strcmp(MRSCont.opts.fit.method, 'LCModel') || strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    [MRSCont] = osp_createTable(MRSCont,'CRLB');
    if qtfyH2O && strcmp(MRSCont.opts.fit.method, 'LCModel')
        [MRSCont] = osp_createTable(MRSCont,'h2oarea');
    end
end
% Look for dynamic fitting results
if strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    [MRSCont] = osp_createTable(MRSCont,'indirect');
end
%% Clean up and save
% Set exit flags
MRSCont.flags.didQuantify           = 1;
diary off
% Save the metabolite tables as TSV with JSON sidecars
exportQuant(MRSCont,saveDestination);
%   Remove amplitudes table
MRSCont.quantify.tables.metab = rmfield(MRSCont.quantify.tables.metab,{'amplMets'});
% Save the output structure to the output folder
% Determine output folder
outputFolder    = MRSCont.outputFolder;
outputFile      = MRSCont.outputFile;
if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end

if MRSCont.flags.isGUI
    MRSCont.flags.isGUI = 0;
    save(fullfile(outputFolder, outputFile), 'MRSCont','-v7.3');
    MRSCont.flags.isGUI = 1;
else
    save(fullfile(outputFolder, outputFile), 'MRSCont','-v7.3');
end

end

%%

%%% Add combinations of metabolites %%%
function MRSCont = addMetabComb(MRSCont,SubSpectraFitted,BasisSetsFitted,ExperimentsFitted,ModelsFitted)
    if ~strcmp(MRSCont.opts.fit.method, 'LCModel')
        %% Loop over all datasets
        for kk = 1:MRSCont.nDatasets(1)
            % tNAA NAA+NAAG
            for ex = 1 : ExperimentsFitted
                for ss = 1 : SubSpectraFitted
                    for mm = 1: BasisSetsFitted
                        for ms = 1 : ModelsFitted
                            idx_1 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'NAA'));
                            idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'NAAG'));
                            if  ~isempty(idx_1) && ~isempty(idx_2)
                                idx_3 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'tNAA'));
                                if isempty(idx_3)
                                    MRSCont.quantify.names.metab{mm,ss,ex,ms}{length(MRSCont.quantify.names.metab{mm,ss,ex,ms})+1} = 'tNAA';
                                end
                                idx_tNAA = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'tNAA'));
                                tNAA = MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_1,:) + MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_2,:);
                                MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_tNAA,:) = tNAA;
                            end
                        end
                    end
                end
            end
            % Glx Glu+Gln
            for ex = 1 : ExperimentsFitted
                for ss = 1 : SubSpectraFitted
                    for mm = 1: BasisSetsFitted
                        for ms = 1 : ModelsFitted
                            idx_1 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'Glu'));
                            idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'Gln'));
                            if  ~isempty(idx_1) && ~isempty(idx_2)
                                idx_3 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'Glx'));
                                if isempty(idx_3)
                                    MRSCont.quantify.names.metab{mm,ss,ex,ms}{length(MRSCont.quantify.names.metab{mm,ss,ex,ms})+1} = 'Glx';
                                end
                                idx_Glx = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'Glx'));
                                Glx = MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_1,:) + MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_2,:);
                                MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_Glx,:) = Glx;
                            end
                        end
                    end
                end
            end
            % tCho GPC+PCh
            for ex = 1 : ExperimentsFitted
                for ss = 1 : SubSpectraFitted
                    for mm = 1: BasisSetsFitted
                        for ms = 1 : ModelsFitted
                            idx_1 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GPC'));
                            idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'PCh'));
                            if  ~isempty(idx_1) && ~isempty(idx_2)
                                idx_3 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'tCho'));
                                if isempty(idx_3)
                                    MRSCont.quantify.names.metab{mm,ss,ex,ms}{length(MRSCont.quantify.names.metab{mm,ss,ex,ms})+1} = 'tCho';
                                end
                                idx_tCho = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'tCho'));
                                tCho = MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_1,:) + MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_2,:);
                                MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_tCho,:) = tCho;
                            end
                        end
                    end
                end
            end
            % tCr Cr+PCr
            for ex = 1 : ExperimentsFitted
                for ss = 1 : SubSpectraFitted
                    for mm = 1: BasisSetsFitted
                        for ms = 1 : ModelsFitted
                            idx_1 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'Cr'));
                            idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'PCr'));
                            if  ~isempty(idx_1) && ~isempty(idx_2)
                                idx_3 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'tCr'));
                                if isempty(idx_3)
                                    MRSCont.quantify.names.metab{mm,ss,ex,ms}{length(MRSCont.quantify.names.metab{mm,ss,ex,ms})+1} = 'tCr';
                                end
                                idx_tCr = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'tCr'));
                                tCr = MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_1,:) + MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_2,:);
                                MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_tCr,:) = tCr;
                            end
                        end
                    end
                end
            end
            %PE+EA
            for ex = 1 : ExperimentsFitted
                for ss = 1 : SubSpectraFitted
                    for mm = 1: BasisSetsFitted
                        for ms = 1 : ModelsFitted
                            idx_1 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'PE'));
                            idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'EA'));
                            if  ~isempty(idx_1) && ~isempty(idx_2)
                                idx_3 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'tEA'));
                                if isempty(idx_3)
                                    MRSCont.quantify.names.metab{mm,ss,ex,ms}{length(MRSCont.quantify.names.metab{mm,ss,ex,ms})+1} = 'tEA';
                                end
                                idx_tEA = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'tEA'));
                                tEA = MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_1,:) + MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_2,:);
                                MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_tEA,:) = tEA;
                            end
                        end
                    end
                end
            end
            %Lac+MM14 - only in Lac-co-editing difference spectra (e.g.
            %GSH-edited MEGA diff1, GABA/GSH HERMES/HERCULES diff2). Also
            %reported if only one of Lac / MM14 is in the model.
            for ex = 1 : ExperimentsFitted
                for ss = 1 : SubSpectraFitted
                    for mm = 1: BasisSetsFitted
                        for ms = 1 : ModelsFitted
                            idx_1 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'Lac'));
                            idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'MM14'));
                            if  (~isempty(idx_1) || ~isempty(idx_2)) && isLacPlusSubSpectrum(MRSCont,mm,ss,ex,ms)
                                idx_3 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'LacPlus'));
                                if isempty(idx_3)
                                    MRSCont.quantify.names.metab{mm,ss,ex,ms}{length(MRSCont.quantify.names.metab{mm,ss,ex,ms})+1} = 'LacPlus';
                                end
                                idx_Lacplus = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'LacPlus'));
                                Lacplus = sum(MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab([idx_1 idx_2],:),1);
                                MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_Lacplus,:) = Lacplus;
                            end
                        end
                    end
                end
            end
            for ms = 1 : ModelsFitted
                for ex = 1 : ExperimentsFitted
                    for ss = 1 : SubSpectraFitted
                        %GABA+coMM3
                        if strcmp(MRSCont.opts.fit.coMM3, '1to1GABA') % fixed GABA coMM3 model
                            for mm = 1: BasisSetsFitted
                                idx_1 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GABA'));
                                if mm == 1
                                    idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'MM3co'));
                                else
                                    idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'MMExp'));
                                end
                                if  ~isempty(idx_1) && ss == 2
                                    idx_3 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GABAplus'));
                                    if isempty(idx_3)
                                        MRSCont.quantify.names.metab{mm,ss,ex,ms}{length(MRSCont.quantify.names.metab{mm,ss,ex,ms})+1} = 'GABAplus';
                                    end
                                    idx_GABAp = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GABAplus'));
                                    if  isempty(idx_2)
                                        GABAp = MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_1,:);
                                    else
                                        GABAp = MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_1,:) + MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_2,:);
                                    end
                                    MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_GABAp,:) = GABAp*2;
                                end
                            end
                        else if strcmp(MRSCont.opts.fit.coMM3, '3to2MM') % fixed MM09 coMM3 model
                                for mm = 1: BasisSetsFitted
                                    idx_1 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GABA'));
                                    if mm == 1
                                        idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'MM09'));
                                    else
                                        idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'MMExp'));
                                    end
                                    if  (~isempty(idx_1) && ~isempty(idx_2))  && ss ==2
                                        idx_3 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GABAplus'));
                                        if isempty(idx_3)
                                            MRSCont.quantify.names.metab{mm,ss,ex,ms}{length(MRSCont.quantify.names.metab{mm,ss,ex,ms})+1} = 'GABAplus';
                                        end
                                        idx_GABAp = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GABAplus'));
                                        GABAp = MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_1,:) + MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_2,:);
                                        MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_GABAp,:) = GABAp;
                                    end
                                end
                            else % Models with a separate comMM3 function or without a co-edited MM function
                                for mm = 1: BasisSetsFitted
                                    idx_1 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GABA'));
                                    if mm == 1
                                        idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'MM3co'));
                                    else
                                        idx_2 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'MMExp'));
                                    end
                                    if  (~isempty(idx_1) && ~isempty(idx_2))  && ss ==2
                                        idx_3 = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GABAplus'));
                                        if isempty(idx_3)
                                            MRSCont.quantify.names.metab{mm,ss,ex,ms}{length(MRSCont.quantify.names.metab{mm,ss,ex,ms})+1} = 'GABAplus';
                                        end
                                        idx_GABAp = find(strcmp(MRSCont.quantify.names.metab{mm,ss,ex,ms},'GABAplus'));
                                        GABAp = MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_1,:) + MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_2,:);
                                        MRSCont.quantify.amplMets{mm,kk,ss,ex,ms}.metab(idx_GABAp,:) = GABAp;
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end
%%% Decide whether Lac+ is meaningful for a fitted subspectrum %%%
function tf = isLacPlusSubSpectrum(MRSCont,mm,ss,ex,ms)
    tf = false;
    if ~(MRSCont.flags.isMEGA || MRSCont.flags.isHERMES || MRSCont.flags.isHERCULES)
        return
    end
    if ~isfield(MRSCont.quantify.names, 'SubSpectra')
        return
    end
    try
        specName = MRSCont.quantify.names.SubSpectra{mm,ss,ex,ms};
    catch
        return
    end
    if isfield(MRSCont.opts, 'editTarget')
        tf = osp_isLacPlusSpectrum(specName, MRSCont.opts.editTarget);
    end
end

%%% Rename or drop the LCModel Lac+MM14 combination %%%
function MRSCont = handleLCModelLacPlus(MRSCont,SubSpectraFitted)
    % LCModel reports the CHCOMB 'Lac+MM14' as 'Lac_MM14' (readLCMFitParams
    % replaces '+' with '_'). In Lac-co-editing difference spectra it is
    % renamed to LacPlus; if LCModel did not report the combination, Lac+
    % is built from whichever of Lac / MM14 was fit (CRLB taken over if
    % there is a single component, NaN otherwise). Elsewhere it is dropped.
    if iscell(MRSCont.fit.results) % DualVoxel - not handled
        return
    end
    for ss = 1 : SubSpectraFitted
        names = MRSCont.quantify.names.metab{1,ss};
        idx = strcmp(names, 'Lac_MM14') | strcmp(names, 'LacPlus'); % LacPlus if already renamed upstream
        if nnz(idx) > 1 % keep only the first occurrence
            dup = find(idx); dup(1) = [];
            MRSCont.quantify.names.metab{1,ss}(dup) = [];
            for kk = 1:MRSCont.nDatasets(1)
                MRSCont.quantify.amplMets{1,kk,ss}.metab(dup) = [];
                MRSCont.quantify.CRLB{1,kk,ss}.metab(dup) = [];
            end
            names = MRSCont.quantify.names.metab{1,ss};
            idx = strcmp(names, 'Lac_MM14') | strcmp(names, 'LacPlus');
        end
        if isLacPlusSubSpectrum(MRSCont,1,ss,1,1)
            if any(idx)
                MRSCont.quantify.names.metab{1,ss}{idx} = 'LacPlus';
            else
                idx_comp = find(ismember(names, {'Lac','MM14'}));
                if isempty(idx_comp)
                    continue
                end
                MRSCont.quantify.names.metab{1,ss}{end+1} = 'LacPlus';
                for kk = 1:MRSCont.nDatasets(1)
                    ampl = MRSCont.quantify.amplMets{1,kk,ss}.metab;
                    MRSCont.quantify.amplMets{1,kk,ss}.metab(end+1) = sum(ampl(idx_comp));
                    crlb = MRSCont.quantify.CRLB{1,kk,ss}.metab;
                    if isscalar(idx_comp)
                        MRSCont.quantify.CRLB{1,kk,ss}.metab(end+1) = crlb(idx_comp);
                    else
                        MRSCont.quantify.CRLB{1,kk,ss}.metab(end+1) = NaN;
                    end
                end
            end
        elseif any(idx)
            MRSCont.quantify.names.metab{1,ss}(idx) = [];
            for kk = 1:MRSCont.nDatasets(1)
                MRSCont.quantify.amplMets{1,kk,ss}.metab(idx) = [];
                MRSCont.quantify.CRLB{1,kk,ss}.metab(idx) = [];
            end
        end
    end
end

%%% Map a gLCM CRLB table onto a list of metabolite names %%%
function crlb = alignCRLBToNames(CRLBtable, names)
    % Returns a [numel(names) x nRows] array (same layout as
    % table2array(CRLBtable)'), with NaN for names without a CRLB.
    vals    = table2array(CRLBtable);
    tblNames = CRLBtable.Properties.VariableNames;
    crlb    = NaN(numel(names), size(vals,1));
    % Quantify names vs. FitObject CRLB names for the combinations
    aliases = struct('GABAplus', {{'GABA+','GABA_'}}, ...
                     'LacPlus',  {{'Lac+','Lac_'}});
    for nn = 1:numel(names)
        candidates = names(nn);
        if isfield(aliases, names{nn})
            candidates = [candidates aliases.(names{nn})]; %#ok<AGROW>
        end
        idx = find(ismember(tblNames, candidates), 1);
        if ~isempty(idx)
            crlb(nn,:) = vals(:,idx)';
        end
    end
end

%%% /Calculate ratios to totale creatine %%%
%%%%%%%%%%%% BELOW ARE THE QUANTIFICATION FUNCTIONS %%%%%%%%%%%%

%%% Calculate ratios to totale creatine %%%
function tCrRatios = quantCr(metsNameStruct, amplMets)
    for ex = 1 : size(amplMets,4)
        for ms = 1 : size(amplMets,5)
            metsName = metsNameStruct.metab{1,1,ex,ms};% Calculate tCr ratios
            idx_Cr  = find(strcmp(metsName,'Cr'));
            idx_PCr = find(strcmp(metsName,'PCr'));
            if isempty(idx_Cr) && isempty(idx_PCr)
                error('Error in OspreyQuantify: Creatine ratios cannot be calculated because neither Cr nor PCr are included in the basis set.')
            elseif isempty(idx_Cr) && ~isempty(idx_PCr)
                tCr{1}.metab = amplMets{1,1,1,ex,ms}.metab(idx_PCr,:);
            elseif ~isempty(idx_Cr) && isempty(idx_PCr)
                tCr{1}.metab = amplMets{1,1,1,ex,ms}.metab(idx_Cr,:);
            elseif ~isempty(idx_Cr) && ~isempty(idx_PCr)
                tCr{1}.metab = amplMets{1,1,1,ex,ms}.metab(idx_Cr,:) + amplMets{1,1,1,ex,ms}.metab(idx_PCr,:);
            end
    
            % If separate fit of sub-spectra has been performed, normalize to 'off' or
            % 'sum'
            tCrNorm = tCr{1,1,1}.metab; % (ex and ms specific)
            for mm = 1 : size(amplMets,1)
                for ss = 1 : size(amplMets,3)
                    if ~isempty(amplMets{mm,1,ss,ex})
                        tCrRatios{mm,ss,ex,ms}.metab = amplMets{mm,1,ss,ex,ms}.metab./tCrNorm;
                    end
                end
            end
        end
    end
end
%%% /Calculate ratios to totale creatine %%%



%%% Calculate raw water-scaled estimates %%%
function rawWaterScaled = quantH2O(metsName, amplMets, amplWater, metsTR, waterTR, metsTE, waterTE,Bo)

% Define constants
PureWaterConc       = 55500;            % mmol/L
WaterVisibility     = 0.65;             % assuming pure white matter


% Look up relaxation times
switch Bo
    case '3T'
        % 3T Water
        % From Wansapura et al. 1999 (JMRI)
        %        T1          T2
        % WM   832 +/- 10  79.2 +/- 0.6
        % GM  1331 +/- 13  110 +/- 2
        T1_Water            = 1.100;            % average of WM and GM, Wansapura et al. 1999 (JMRI)
        T2_Water            = 0.095;            % average of WM and GM, Wansapura et al. 1999 (JMRI)

    case '7T'
        % 7T Water
        %        T1          T2
        % WM    1220         50
        % GM    2130         55
        T1_Water            = 1.675;            % average of WM and GM, Rooney et al. 2007 (MRM)
        T2_Water            = 0.0525;            % average of WM and GM, Bartha et al. 2002 (MRM)
end

for ms = 1: size(amplMets,5)
    for ex = 1 : size(amplMets,4)
        for mm = 1 : size(amplMets,1)
            % Metabolites
            for ss = 1 : size(amplMets,3)
                for kk = 1:length(metsName.metab{mm,ss,ex,ms})
                    [T1_Metab_GM(kk), T1_Metab_WM(kk), T2_Metab_GM(kk), T2_Metab_WM(kk)] = lookUpRelaxTimes(metsName.metab{mm,ss,ex,ms}{kk},Bo);
                    % average across GM and WM
                    T1_Metab(kk) = mean([T1_Metab_GM(kk) T1_Metab_WM(kk)]);
                    T2_Metab(kk) = mean([T2_Metab_GM(kk) T2_Metab_WM(kk)]);
                    T1_Factor(kk) = (1-exp(-waterTR./T1_Water)) ./ (1-exp(-metsTR./T1_Metab(kk)));
                    T2_Factor(kk) = exp(-waterTE./T2_Water) ./ exp(-metsTE./T2_Metab(kk));
    
                    % Calculate
                    if ~isempty(amplMets{mm,1,ss,ex,ms})
                        rawWaterScaled{mm,ss,ex,ms}.metab(kk,:) = (amplMets{mm,1,ss,ex,ms}.metab(kk,:) ./ amplWater) .* PureWaterConc ...
                            .* WaterVisibility .* T1_Factor(kk) .* T2_Factor(kk);
                    end
                end
            end
        end
    end
end
end
%%% /Calculate raw water-scaled estimates %%%



%%% Calculate CSF-corrected water-scaled estimates %%%
function CSFWaterScaled = quantCSF(rawWaterScaled, fCSF,SubSpectraFitted)

% Simply divide the raw water-scaled, but tissue-uncorrected values by the
% non-CSF fraction:
for ms = 1:size(rawWaterScaled,4)
    for ex = 1 : size(rawWaterScaled,3)
        for ss = 1 : SubSpectraFitted
            for mm = 1 : size(rawWaterScaled,1)
                if ~isempty(rawWaterScaled{mm,ss})
                    CSFWaterScaled{mm,ss,ex,ms}.metab = rawWaterScaled{mm,ss,ex,ms}.metab ./ (1 - fCSF);
                end
            end
        end
    end
end
end
%%% /Calculate CSF-corrected water-scaled estimates %%%



%%% Calculate tissue-corrected water-scaled estimates %%%
function TissCorrWaterScaled = quantTiss(metsName, amplMets, amplWater, metsTR, waterTR, metsTE, waterTE, fGM, fWM, fCSF,Bo)
% This function calculates water-scaled, tissue-corrected metabolite
% estimates in molal units, according to Gasparovic et al, Magn Reson Med
% 55:1219-26 (2006).

% Define Constants
switch Bo
    case '3T'
        % Water relaxation 3 T
        % From Lu et al. 2005 (JMRI)
        % CSF T1 = 3817 +/- 424msec - but state may underestimated and that 4300ms
        % is likely more accurate - but the reference is to an ISMRM 2001 abstract
        % MacKay (last author) 2006 ISMRM abstract has T1 CSF = 3300 ms
        % CSF T2 = 503.0 +/- 64.3 Piechnik MRM 2009; 61: 579
        % However, other values from Stanisz et al:
        % CPMG for T2, IR for T1
        % T2GM = 99 +/ 7, lit: 71+/- 10 (27)
        % T1GM = 1820 +/- 114, lit 1470 +/- 50 (29)
        % T2WM = 69 +/-3 lit 56 +/- 4 (27)
        % T1WM = 1084 +/- 45 lit 1110 +/- 45 (29)
        T1w_WM    = 0.832;
        T2w_WM    = 0.0792;
        T1w_GM    = 1.331;
        T2w_GM    = 0.110;
        T1w_CSF   = 3.817;
        T2w_CSF   = 0.503;
    case '7T'
        % Water relaxation 7 T
        % T1 from Rooney et al. 2007 (MRM)
        % T2 from Bartha et al. 2002 (MRM)
        T1w_WM    = 1.220;
        T2w_WM    = 0.050;
        T1w_GM    = 2.130;
        T2w_GM    = 0.055;
        T1w_CSF   = 4.425;
        T2w_CSF   = 0.141;
end

% Determine concentration of water in GM, WM and CSF
% Gasparovic et al. 2006 (MRM) uses relative densities, ref to
% Ernst et al. 1993 (JMR)
% fGM = 0.78
% fWM = 0.65
% fCSF = 0.97
% such that
% concw_GM = 0.78 * 55.51 mol/kg = 43.30
% concw_WM = 0.65 * 55.51 mol/kg = 36.08
% concw_CSF = 0.97 * 55.51 mol/kg = 53.84
concW_GM    = 43.30*1e3;
concW_WM    = 36.08*1e3;
concW_CSF   = 53.84*1e3;
molal_concW = 55.51*1e3;

% Gasparovic et al. method
% Calculate molal fractions from volume fractions (equivalent to eqs. 5-7 in Gasparovic et al., 2006)
molal_fGM  = (fGM*concW_GM) ./ (fGM*concW_GM + fWM*concW_WM + fCSF*concW_CSF);
molal_fWM  = (fWM*concW_WM) ./ (fGM*concW_GM + fWM*concW_WM + fCSF*concW_CSF);
molal_fCSF = (fCSF*concW_CSF) ./ (fGM*concW_GM + fWM*concW_WM + fCSF*concW_CSF);

for ms = 1 : size(amplMets,5)
    for ex = 1 : size(amplMets,4)
        for mm = 1 : size(amplMets,1)
            for ss = 1 : size(amplMets,3)
                % Metabolites
                for kk = 1:length(metsName.metab{mm,ss,ex,ms})
                    [T1_Metab_GM(kk), T1_Metab_WM(kk), T2_Metab_GM(kk), T2_Metab_WM(kk)] = lookUpRelaxTimes(metsName.metab{mm,ss,ex,ms}{kk},Bo);
                    % average across GM and WM
                    T1_Metab(kk) = mean([T1_Metab_GM(kk) T1_Metab_WM(kk)]);
                    T2_Metab(kk) = mean([T2_Metab_GM(kk) T2_Metab_WM(kk)]);
    
                    % Calculate water-scaled, tissue-corrected molal concentration
                    % estimates
                    if ~isempty(amplMets{mm,1,ss,ex,ms})
                        TissCorrWaterScaled{mm,ss,ex,ms}.metab(kk,:) = (amplMets{mm,1,ss,ex,ms}.metab(kk,:) ./ amplWater(ex)) .* molal_concW ...
                            .* (molal_fGM  * (1 - exp(-waterTR/T1w_GM)) * exp(-waterTE/T2w_GM) / ((1 - exp(-metsTR/T1_Metab(kk))) * exp(-metsTE/T2_Metab(kk))) + ...
                            molal_fWM  * (1 - exp(-waterTR/T1w_WM)) * exp(-waterTE/T2w_WM) / ((1 - exp(-metsTR/T1_Metab(kk))) * exp(-metsTE/T2_Metab(kk))) + ...
                            molal_fCSF * (1 - exp(-waterTR/T1w_CSF)) * exp(-waterTE/T2w_CSF) / ((1 - exp(-metsTR/T1_Metab(kk))) * exp(-metsTE/T2_Metab(kk)))) ./ ...
                            (1 - molal_fCSF);
                    end
                end
            end
        end
    end
end
end
%%% /Calculate CSF-corrected water-scaled estimates %%%


%%% Calculate tissue-corrected water-scaled estimates using the relaxometry atlas %%%
function [TissCorrWaterScaled, AtlasRelax] = quantTissAtlas(metsName, amplMets, amplWater, metsTR, waterTR, metsTE, waterTE, fGM, fWM, fCSF, Bo, CoregPath, AtlasPath, Age, Age_correct)
% This function calculates water-scaled, tissue-corrected metabolite
% estimates in molal units, according to Gasparovic et al, Magn Reson Med
% 55:1219-26 (2006).

% Additionally it performs atlas-based regional (and age) dependent
% correction: Simegn et al 2024

% Define Constants
switch Bo
    case '3T'
        atlas_filename = fullfile(AtlasPath,'atlas_130.nii'); % EVE ATLAS, symmetrizwed by L/R parcels, in SPM space
        ATLASvol  = spm_vol(atlas_filename);
        lookup_filename = fullfile(AtlasPath,'AtlasLookUpTable.mat'); % Load the lookup table for parcel indices
        load(lookup_filename)

        %load voxel mask
        [Path,FName,Ext] = fileparts(CoregPath);
        voxel_mask_filename = CoregPath;
        Rvoxel_mask_filename = fullfile(Path,['r',FName,Ext]);

        if(isfile(Rvoxel_mask_filename)~=1)
            % Need to reslice the voxel mask to the atlas raster
            if ~exist(voxel_mask_filename) && exist([voxel_mask_filename,'.gz'])
                gunzip([voxel_mask_filename,'.gz']);
            end
            clear matlabbatch
            matlabbatch{1}.spm.spatial.coreg.write.ref = {atlas_filename};
            matlabbatch{1}.spm.spatial.coreg.write.source = {voxel_mask_filename};
            matlabbatch{1}.spm.spatial.coreg.write.roptions.interp = 0;
            matlabbatch{1}.spm.spatial.coreg.write.roptions.wrap = [0 0 0];
            matlabbatch{1}.spm.spatial.coreg.write.roptions.mask = 0;
            matlabbatch{1}.spm.spatial.coreg.write.roptions.prefix = 'r';
            spm_jobman('run',matlabbatch);
        end

        %load resliced voxel mask
        vol_mask = spm_vol(Rvoxel_mask_filename);
        Parcels_vol      = ATLASvol(1).private.dat(:,:,:,1) .* vol_mask(1).private.dat(:,:,:);

        %count the unique parcel elements in the voxel (ignoring zeros)
        unique_parcels = unique(Parcels_vol(:));
        unique_parcels = round(unique_parcels(unique_parcels~=0)); %contains parcel indices for parcels in MRS voxel
        n_unique_parcels  = histc(Parcels_vol(:),unique_parcels);
        n_unique_parcels = n_unique_parcels(unique_parcels~=0); %contains voxel-counts for parcels in MRS voxel

        %Extract T1 and T2 for each parcel
        T1_voxel_mask_parcels=zeros(size(unique_parcels));
        T2_voxel_mask_parcels=zeros(size(unique_parcels));
        GM =zeros(size(unique_parcels));
        WM =zeros(size(unique_parcels));
        for ii=1:length(unique_parcels)
           if(Age_correct)
               T1_voxel_mask_parcels(ii) = AtlasLookUpTable.T1(unique_parcels(ii)) + (Age-30)*AtlasLookUpTable.T1_slope(unique_parcels(ii));
               T2_voxel_mask_parcels(ii) = AtlasLookUpTable.T2(unique_parcels(ii)) + (Age-30)*AtlasLookUpTable.T2_slope(unique_parcels(ii));
           else
               T1_voxel_mask_parcels(ii) = AtlasLookUpTable.T1(unique_parcels(ii));
               T2_voxel_mask_parcels(ii) = AtlasLookUpTable.T2(unique_parcels(ii));
           end
           GM(ii) = AtlasLookUpTable.GM(unique_parcels(ii));
           WM(ii) = AtlasLookUpTable.WM(unique_parcels(ii));
        end
        %Calculate weighted mean of T1 and T2 for GM and WM
        T1w_GM= sum(T1_voxel_mask_parcels(GM==1).*n_unique_parcels(GM==1))./sum(n_unique_parcels(GM==1));
        T2w_GM= sum(T2_voxel_mask_parcels(GM==1).*n_unique_parcels(GM==1))./sum(n_unique_parcels(GM==1));
        T1w_WM= sum(T1_voxel_mask_parcels(WM==1).*n_unique_parcels(WM==1))./sum(n_unique_parcels(WM==1));
        T2w_WM= sum(T2_voxel_mask_parcels(WM==1).*n_unique_parcels(WM==1))./sum(n_unique_parcels(WM==1));
        AtlasRelax = [T1w_GM T1w_WM T2w_GM T2w_WM];
        T1w_CSF   = 3.817;
        T2w_CSF   = 0.503;
    case '7T'
        error('No atlas for 7T yet!')
end

% Determine concentration of water in GM, WM and CSF
% Gasparovic et al. 2006 (MRM) uses relative densities, ref to
% Ernst et al. 1993 (JMR)
% fGM = 0.78
% fWM = 0.65
% fCSF = 0.97
% such that
% concw_GM = 0.78 * 55.51 mol/kg = 43.30
% concw_WM = 0.65 * 55.51 mol/kg = 36.08
% concw_CSF = 0.97 * 55.51 mol/kg = 53.84
concW_GM    = 43.30*1e3;
concW_WM    = 36.08*1e3;
concW_CSF   = 53.84*1e3;
molal_concW = 55.51*1e3;

% Gasparovic et al. method
% Calculate molal fractions from volume fractions (equivalent to eqs. 5-7 in Gasparovic et al., 2006)
molal_fGM  = (fGM*concW_GM) ./ (fGM*concW_GM + fWM*concW_WM + fCSF*concW_CSF);
molal_fWM  = (fWM*concW_WM) ./ (fGM*concW_GM + fWM*concW_WM + fCSF*concW_CSF);
molal_fCSF = (fCSF*concW_CSF) ./ (fGM*concW_GM + fWM*concW_WM + fCSF*concW_CSF);

for ms = 1:size(amplMets,5)
    for ex = 1 : size(amplMets,4)
        for mm = 1 : size(amplMets,1)
            for ss = 1 : size(amplMets,3)
                % Metabolites
                for kk = 1:length(metsName.metab{mm,ss,ex,ms})
                    [T1_Metab_GM(kk), T1_Metab_WM(kk), T2_Metab_GM(kk), T2_Metab_WM(kk)] = lookUpRelaxTimes(metsName.metab{mm,ss,ex,ms}{kk},Bo);
                    % average across GM and WM
                    T1_Metab(kk) = mean([T1_Metab_GM(kk) T1_Metab_WM(kk)]);
                    T2_Metab(kk) = mean([T2_Metab_GM(kk) T2_Metab_WM(kk)]);
        
                    % Calculate water-scaled, tissue-corrected molal concentration
                    % estimates
                    if ~isempty(amplMets{mm,1,ss,ex,ms})
                        TissCorrWaterScaled{mm,ss,ex,ms}.metab(kk,:) = (amplMets{mm,1,ss,ex,ms}.metab(kk,:) ./ amplWater) .* molal_concW ...
                            .* (molal_fGM  * (1 - exp(-waterTR/T1w_GM)) * exp(-waterTE/T2w_GM) / ((1 - exp(-metsTR/T1_Metab(kk))) * exp(-metsTE/T2_Metab(kk))) + ...
                            molal_fWM  * (1 - exp(-waterTR/T1w_WM)) * exp(-waterTE/T2w_WM) / ((1 - exp(-metsTR/T1_Metab(kk))) * exp(-metsTE/T2_Metab(kk))) + ...
                            molal_fCSF * (1 - exp(-waterTR/T1w_CSF)) * exp(-waterTE/T2w_CSF) / ((1 - exp(-metsTR/T1_Metab(kk))) * exp(-metsTE/T2_Metab(kk)))) ./ ...
                            (1 - molal_fCSF);
                    end
                end
            end
        end
    end
end

% Determine concentration of water in GM, WM and CSF
% Gasparovic et al. 2006 (MRM) uses relative densities, ref to
% Ernst et al. 1993 (JMR)
% fGM = 0.78
% fWM = 0.65
% fCSF = 0.97
% such that
% concw_GM = 0.78 * 55.51 mol/kg = 43.30
% concw_WM = 0.65 * 55.51 mol/kg = 36.08
% concw_CSF = 0.97 * 55.51 mol/kg = 53.84
concW_GM    = 43.30*1e3;
concW_WM    = 36.08*1e3;
concW_CSF   = 53.84*1e3;
molal_concW = 55.51*1e3;

% Gasparovic et al. method
% Calculate molal fractions from volume fractions (equivalent to eqs. 5-7 in Gasparovic et al., 2006)
molal_fGM  = (fGM*concW_GM) ./ (fGM*concW_GM + fWM*concW_WM + fCSF*concW_CSF);
molal_fWM  = (fWM*concW_WM) ./ (fGM*concW_GM + fWM*concW_WM + fCSF*concW_CSF);
molal_fCSF = (fCSF*concW_CSF) ./ (fGM*concW_GM + fWM*concW_WM + fCSF*concW_CSF);

for ms = 1 : size(amplMets,5)
    for ex = 1 : size(amplMets,4)
        for mm = 1 : size(amplMets,1)
            for ss = 1 : size(amplMets,3)
                % Metabolites
                for kk = 1:length(metsName.metab{mm,ss,ex,ms})
                    [T1_Metab_GM(kk), T1_Metab_WM(kk), T2_Metab_GM(kk), T2_Metab_WM(kk)] = lookUpRelaxTimes(metsName.metab{mm,ss,ex,ms}{kk},Bo);
                    % average across GM and WM
                    T1_Metab(kk) = mean([T1_Metab_GM(kk) T1_Metab_WM(kk)]);
                    T2_Metab(kk) = mean([T2_Metab_GM(kk) T2_Metab_WM(kk)]);
        
                    % Calculate water-scaled, tissue-corrected molal concentration
                    % estimates
                    if ~isempty(amplMets{mm,1,ss,ex,ms})
                        TissCorrWaterScaled{mm,ss,ex,ss}.metab(kk,:) = (amplMets{mm,1,ss,ex,ms}.metab(kk,:) ./ amplWater) .* molal_concW ...
                            .* (molal_fGM  * (1 - exp(-waterTR/T1w_GM)) * exp(-waterTE/T2w_GM) / ((1 - exp(-metsTR/T1_Metab(kk))) * exp(-metsTE/T2_Metab(kk))) + ...
                            molal_fWM  * (1 - exp(-waterTR/T1w_WM)) * exp(-waterTE/T2w_WM) / ((1 - exp(-metsTR/T1_Metab(kk))) * exp(-metsTE/T2_Metab(kk))) + ...
                            molal_fCSF * (1 - exp(-waterTR/T1w_CSF)) * exp(-waterTE/T2w_CSF) / ((1 - exp(-metsTR/T1_Metab(kk))) * exp(-metsTE/T2_Metab(kk)))) ./ ...
                            (1 - molal_fCSF);
                    end
                end
            end
        end
    end
end
end
%%%/ Calculate tissue-corrected water-scaled estimates using the relaxometry atlas %%%


%%% Calculate alpha-corrected water-scaled GABA estimates %%%
function [AlphaCorrWaterScaled, AlphaCorrWaterScaledGroupNormed] = quantAlpha(metsName, amplMets, amplWater, metsTR, waterTR, metsTE, waterTE, fGM, fWM, fCSF, meanfGM, meanfWM,coMM3,Bo)
% This function calculates water-scaled, alpha-corrected GABA
% estimates in molal units, according to Gasparovic et al, Magn Reson Med
% 55:1219-26 (2006).

% Define Constants
switch Bo
    case '3T'
        % Water relaxation 3 T
        % From Lu et al. 2005 (JMRI)
        % CSF T1 = 3817 +/- 424msec - but state may underestimated and that 4300ms
        % is likely more accurate - but the reference is to an ISMRM 2001 abstract
        % MacKay (last author) 2006 ISMRM abstract has T1 CSF = 3300 ms
        % CSF T2 = 503.0 +/- 64.3 Piechnik MRM 2009; 61: 579
        % However, other values from Stanisz et al:
        % CPMG for T2, IR for T1
        % T2GM = 99 +/ 7, lit: 71+/- 10 (27)
        % T1GM = 1820 +/- 114, lit 1470 +/- 50 (29)
        % T2WM = 69 +/-3 lit 56 +/- 4 (27)
        % T1WM = 1084 +/- 45 lit 1110 +/- 45 (29)
        T1w_WM    = 0.832;
        T2w_WM    = 0.0792;
        T1w_GM    = 1.331;
        T2w_GM    = 0.110;
        T1w_CSF   = 3.817;
        T2w_CSF   = 0.503;
    case '7T'
        % Water relaxation 7 T
        % T1 from Rooney et al. 2007 (MRM)
        % T2 from Bartha et al. 2002 (MRM)
        T1w_WM    = 1.220;
        T2w_WM    = 0.050;
        T1w_GM    = 2.130;
        T2w_GM    = 0.055;
        T1w_CSF   = 4.425;
        T2w_CSF   = 0.141;
end

% Determine concentration of water in GM, WM and CSF
% Gasparovic et al. 2006 (MRM) uses relative densities, ref to
% Ernst et al. 1993 (JMR)
% fGM = 0.78
% fWM = 0.65
% fCSF = 0.97
% such that
% concw_GM = 0.78 * 55.51 mol/kg = 43.30
% concw_WM = 0.65 * 55.51 mol/kg = 36.08
% concw_CSF = 0.97 * 55.51 mol/kg = 53.84
concW_GM    = 43.30*1e3;
concW_WM    = 36.08*1e3;
concW_CSF   = 53.84*1e3;

% Calculate alpha correction factor for GABA/Glx
cWM = 1; % concentration of GABA/Glx in pure WM
cGM = 2; % concentration of GABA/Glx in pure GM
metabNames = {'GABA','Glu','Gln','Glx'};
alpha = cWM/cGM;
CorrFactor = (meanfGM + alpha.*meanfWM) ./ ((fGM + alpha.*fWM) .* (meanfGM + meanfWM));

for ms = 1 : size(amplMets,5)
    for ex = 1 : size(amplMets,4)
        for mm = 1 : size(amplMets,1)
            for ss = 1 : size(amplMets,3)
                for AlphaMets = 1 : length(metabNames)
                    idx  = find(strcmp(metsName.metab{mm,ss,ex,ms},metabNames{AlphaMets}));
    
                    [T1_Metab_GM, T1_Metab_WM, T2_Metab_GM, T2_Metab_WM] = lookUpRelaxTimes(metsName.metab{mm,ss,ex,ms}{idx},Bo);
                    % average across GM and WM
                    T1_Metab = mean([T1_Metab_GM T1_Metab_WM]);
                    T2_Metab = mean([T2_Metab_GM T2_Metab_WM]);
                    ConcIU_TissCorr_Harris{mm,ss,ex,ms} = (amplMets{mm,1,ss,ex,ms}.metab(idx) ./ amplWater(ex)) ...
                            .* (fGM * concW_GM * (1 - exp(-waterTR/T1w_GM)) * exp(-waterTE/T2w_GM) / ((1 - exp(-metsTR/T1_Metab)) * exp(-metsTE/T2_Metab)) + ...
                                fWM * concW_WM * (1 - exp(-waterTR/T1w_WM)) * exp(-waterTE/T2w_WM) / ((1 - exp(-metsTR/T1_Metab)) * exp(-metsTE/T2_Metab)) + ...
                                fCSF * concW_CSF * (1 - exp(-waterTR/T1w_CSF)) * exp(-waterTE/T2w_CSF) / ((1 - exp(-metsTR/T1_Metab)) * exp(-metsTE/T2_Metab)));
    
                    AlphaCorrWaterScaled{mm,ss,ex,ms}(:,AlphaMets) = ConcIU_TissCorr_Harris{mm,ss,ex,ms} ./ (fGM + alpha*fWM);
                    AlphaCorrWaterScaledGroupNormed{mm,ss,ex,ms}(:,AlphaMets) = ConcIU_TissCorr_Harris{mm,ss,ex,ms} .* CorrFactor;
                end
    
                if ~isempty(find(strcmp(metsName.metab{mm,ss,ex,ms},'GABAplus')))
                    % GABA (Harris et al, J Magn Reson Imaging 42:1431-1440 (2015))
                    idx_GABA  = find(strcmp(metsName.metab{mm,ss,ex,ms},'GABA'));
                    idx_GABAp  = find(strcmp(metsName.metab{mm,ss,ex,ms},'GABAplus'));
                    [T1_Metab_GM, T1_Metab_WM, T2_Metab_GM, T2_Metab_WM] = lookUpRelaxTimes(metsName.metab{mm,ss,ex,ms}{idx_GABA},Bo);
                    % average across GM and WM
                    T1_Metab = mean([T1_Metab_GM T1_Metab_WM]);
                    T2_Metab = mean([T2_Metab_GM T2_Metab_WM]);
                    ConcIU_TissCorr_Harris{mm,ss,ex,ms} = (amplMets{mm,1,ss,ex,ms}.metab(idx_GABAp) ./ amplWater(ex)) ...
                        .* (fGM * concW_GM * (1 - exp(-waterTR/T1w_GM)) * exp(-waterTE/T2w_GM) / ((1 - exp(-metsTR/T1_Metab)) * exp(-metsTE/T2_Metab)) + ...
                        fWM * concW_WM * (1 - exp(-waterTR/T1w_WM)) * exp(-waterTE/T2w_WM) / ((1 - exp(-metsTR/T1_Metab)) * exp(-metsTE/T2_Metab)) + ...
                        fCSF * concW_CSF * (1 - exp(-waterTR/T1w_CSF)) * exp(-waterTE/T2w_CSF) / ((1 - exp(-metsTR/T1_Metab)) * exp(-metsTE/T2_Metab)));
    
                    AlphaCorrWaterScaled{mm,ss,ex,ms}(:,end+1) = ConcIU_TissCorr_Harris{mm,ss,ex,ms} ./ (fGM + alpha*fWM);
                    AlphaCorrWaterScaledGroupNormed{mm,ss,ex,ms}(:,end+1) = ConcIU_TissCorr_Harris{mm,ss,ex,ms} .* CorrFactor;
                end
            end
        end
    end
end
end
%%% /Calculate alpha-corrected water-scaled GABA estimates %%%



%%% Lookup function for metabolite relaxation times %%%
function [T1_GM, T1_WM, T2_GM, T2_WM] = lookUpRelaxTimes(metName,Bo)

% Look up table below
switch Bo
    case '3T'
        % T1 values for NAA, Glu, Cr, Cho, mI from Mlynarik et al, NMR Biomed
        % 14:325-331 (2001)
        % T1 for GABA from Puts et al, J Magn Reson Imaging 37:999-1003 (2013)
        % T2 values from Wyss et al, Magn Reson Med 80:452-461 (2018)
        % T2 values are averaged between OCC and pACC for GM; and PVWM for WM
        % Structure is [T1_GM T1_WM T2_GM T2_WM]
        relax.Asc   = [1340 1190 (125+105)/2 172];
        relax.Asp   = [1340 1190 (111+90)/2 148];
        relax.Cr    = [1460 1240 (148+144)/2 166]; % 3.03 ppm resonance; 3.92 ppm signal is taken care of by -CrCH2 during fitting
        relax.GABA  = [1310 1310 (102+75)/2 (102+75)/2]; % No WM estimate available; take GM estimate; both in good accordance with 88 ms reported by Edden et al
        relax.Glc   = [1340 1190 (117+88)/2 155]; % Glc1: [1310 1310 (128+90)/2 156];
        relax.Gln   = [1340 1190 (122+99)/2 168];
        relax.Glu   = [1270 1170 (135+122)/2 124];
        relax.Gly   = [1340 1190 (102+81)/2 152];
        relax.GPC   = [1300 1080 (274+222)/2 218]; % This is the Choline singlet (3.21 ppm, tcho2 in the paper); glycerol is tcho: [1310 1310 (257+213)/2 182]; % choline multiplet is tcho1: [1310 1310 (242+190)/2 178];
        relax.GSH   = [1340 1190 (100+77)/2 145]; % This is the cysteine signal (GSH1 in the paper), glycine is GSH: [1310 1310 (99+72)/2 145]; % glutamate is GSH2: [1310 1310 (102+76)/2 165];
        relax.Lac   = [1340 1190 (110+99)/2 159];
        relax.mI   = [1230 1010 (244+229)/2 161];
        relax.NAA   = [1470 1350 (253+263)/2 343]; % This is the 2.008 ppm acetyl signal (naa in the paper); aspartyl is naa1: [1310 1310 (223+229)/2 310];
        relax.NAAG  = [1340 1190 (128+107)/2 185]; % This is the 2.042 ppm acetyl signal (naag in the paper); aspartyl is naag1: [1310 1310 (108+87)/2 180]; % glutamate is NAAG2: [1310 1310 (110+78)/2 157];
        relax.PCh   = [1300 1080 (274+221)/2 213]; % This is the singlet (3.20 ppm, tcho4 in the paper); multiple is tcho3: [1310 1310 (243+191)/2 178];
        relax.PCr   = [1460 1240 (148+144)/2 166]; % 3.03 ppm resonance; 3.92 ppm signal is taken care of by -CrCH2 during fitting; same as Cr
        relax.PE    = [1340 1190 (119+86)/2 158];
        relax.Scy   = [1340 1190 (125+107)/2 170];
        relax.Tau   = [1340 1190 (123+102)/2 (123+102)/2]; % No WM estimate available; take GM estimate
        relax.tNAA  = [(1470+1340)/2 (1350+1190)/2 (253+263+128+107)/4 (343+185)/2]; % Mean values from NAA + NAAG
        relax.tCr  = [(1460+1460)/2 (1240+1240)/2 (148+144+148+144)/4 (166+166)/2]; % Mean values from Cr + PCr
        relax.tCho  = [(1300+1080)/2 (1080+1080)/2 (274+222+274+221)/4 (218+213)/2]; % Mean values from GPC + PCh
        relax.Glx  = [(1340+1270)/2 (1190+1170)/2 (122+99+135+122)/4 (168+124)/2]; % Mean values from Glu + Glx
        
        % Check if metabolite name is in the look-up table
        if iscell(metName) && length(metName)==1
            metName = metName{1};
        end
        if ~iscell(metName) && (isfield(relax, metName))
            T1_GM = relax.(metName)(1) * 1e-3;
            T1_WM = relax.(metName)(2) * 1e-3;
            T2_GM = relax.(metName)(3) * 1e-3;
            T2_WM = relax.(metName)(4) * 1e-3;
        else
            % If not, use an average
            T1_GM = 1340 * 1e-3;
            T1_WM = 1190 * 1e-3;
            T2_GM = 140 * 1e-3;
            T2_WM = 169 * 1e-3;
        end
    case '7T'
        % T2 values of water, NAA, tCr, tCho, sI, mI, Glu,GSH, mI,
        % and Tau are taken from Marjanska et al. 2011 (NMR
        % 10.1002/nbm.1754). It was averaged across 4 regions OCC, SM1, BG, CER
        % Penner et al (2014) https://doi.org/10.1002/mrm.25380 for
        relax.Asc   = [1530 1484 127 128]; % This is the average from tNAA, tCr, tCho, Glx, and mI
        relax.Asp   = [1530 1484 127 128]; % This is the average from tNAA, tCr, tCho, Glx, and mI
        relax.Cr    = [1740 1780 107 107]; % Taken from tCr
        relax.GABA  = [1334 1334 87 87]; % Andreychenko et al. (2012) 10.1002/nbm.2997
        relax.Glc   = [1530 1484 127 128]; % This is the average from tNAA, tCr, tCho, Glx, and mI
        relax.Gln   = [1640 1740 107 107]; %T1 from Mlynarik et al. (2012) 10.1002/mrm.24352 % T2 as Gln
        relax.Glu   = [1610 1750 107 117]; % T1 from Mlynarik et al. (2012) 10.1002/mrm.24352, T2 from https://doi.org/10.1371/journal.pone.0215210
        relax.Gly   = [1530 1484 127 128]; % This is the average from tNAA, tCr, tCho, Glx, and mI
        relax.GPC   = [1510 1320  153 153]; % Taken from tCho
        relax.GSH   = [1140 1060 79 79]; % Entire molecule; T1 from Mlynarik et al. (2012) 10.1002/mrm.24352
        relax.Lac   = [1530 1484 182 182]; % The use of MEGA-sLASER with J-refocusing echo time extension to measure the proton T2 of lactate in healthy human brain at 7 T ISMRM
        relax.mI   = [1280 1190 111 111]; %T1 from Mlynarik et al. (2012) 10.1002/mrm.24352
        relax.NAA   = [1780 1830 155 155]; % This is the 2.008 ppm acetyl signal (naa in the paper); aspartyl is naa1: [1310 1310 110 110]; T1 from Mlynarik et al. (2012) 10.1002/mrm.24352
        relax.NAAG  = [1210 940 155 155]; % This is the 2.042 ppm acetyl signal (naag in the paper); aspartyl is naag1: [1310 1310 (108+87)/2 180]; % glutamate is NAAG2: [1310 1310 (110+78)/2 157];
        relax.PCh   = [1510 1320  153 153]; % Taken from tCho
        relax.PCr   = [1740 1780 107 107]; % Taken from tCr
        relax.PE    = [1310 1320 182 182]; %T1 from Mlynarik et al. (2012) 10.1002/mrm.24352; No reference values available. T2s copied from Lac (closest match at 3T)
        relax.sI   = [1310 1230 105 105]; %T1 from Mlynarik et al. (2012) 10.1002/mrm.24352 T2 from https://onlinelibrary.wiley.com/doi/full/10.1002/mrm.24352
        relax.Tau   = [2150 2090 97 97]; %T1 from Mlynarik et al. (2012) 10.1002/mrm.24352 % T2 as Gln
        relax.tNAA  = [1495 1385 155 155]; % Mean values from NAA + NAAG
        relax.tCr  = [1740 1780 107 107]; % The singlet peak ar 3 ppm. 3.9 ppm peak values are [1240 1190 94 94] %T1 from Mlynarik et al. (2012)
        relax.tCho  = [1510 1320  153 153]; % Entire molecule; T1 from Mlynarik et al. (2012) 10.1002/mrm.24352
        relax.Glx  = [1625 1745 107 112]; % Mean values from Glu + Glx
        
        % Check if metabolite name is in the look-up table
        if iscell(metName) && length(metName)==1
            metName = metName{1};
        end
        if ~iscell(metName) && (isfield(relax, metName))
            T1_GM = relax.(metName)(1) * 1e-3;
            T1_WM = relax.(metName)(2) * 1e-3;
            T2_GM = relax.(metName)(3) * 1e-3;
            T2_WM = relax.(metName)(4) * 1e-3;
        else
            % If not, use an average
            T1_GM = 1530 * 1e-3; % This is the average from tNAA, tCr, tCho, Glx, and mI
            T1_WM = 1484 * 1e-3; % This is the average from tNAA, tCr, tCho, Glx, and mI
            T2_GM = 127 * 1e-3; % This is the average from tNAA, tCr, tCho, Glx, and mI
            T2_WM = 128 * 1e-3; % This is the average from tNAA, tCr, tCho, Glx, and mI
        end
end

end
%%% / Lookup function for metabolite relaxation times %%%

%%% Function to create metabolite overview in MATLAB table format %%%
function [MRSCont] = osp_createTable(MRSCont, qtfyType)
if ~strcmp(MRSCont.opts.fit.method, 'LCModel') && ~strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    subspecs = size(MRSCont.fit.results.metab.fitParams,3);
    mmmodels  = size(MRSCont.fit.results.metab.fitParams,1);
    models = 1;
    voxels = 1;
    experiments = 1;
elseif strcmp(MRSCont.opts.fit.method, 'Osprey_gLCM')
    subspecs = size(MRSCont.fit.results.metab,3);
    mmmodels = size(MRSCont.fit.results.metab,1);
    experiments = size(MRSCont.fit.results.metab,4);
    models = size(MRSCont.fit.results.metab,5);
    voxels = 1;
elseif strcmp(MRSCont.opts.fit.method, 'LCModel')
    subspecs = size(MRSCont.fit.results.metab.fitParams,3);
    mmmodels = size(MRSCont.fit.results.metab.fitParams,1);
    experiments = 1;
    models = 1;
    voxels = 1;
else
    subspecs = 1;
    mmmodels = 1;
    models = 1;
    voxels = 1;
    experiments = 1;
end
if ~(strcmp(qtfyType, 'AlphaCorrWaterScaled') || strcmp(qtfyType, 'AlphaCorrWaterScaledGroupNormed'))
    if ~(strcmp(qtfyType, 'amplMets') || strcmp(qtfyType, 'CRLB') ||strcmp(qtfyType, 'h2oarea') ||strcmp(qtfyType, 'indirect') )
        % Extract metabolite names from basisset
        for ms = 1: models
            for ex = 1 : experiments
                for ss = 1 : subspecs
                    for mm = 1: mmmodels
                        names = MRSCont.quantify.names.metab{mm,ss,ex,ms};
                        for rr = 1  : voxels
                            if ~isempty(MRSCont.quantify.metab.(qtfyType){mm,1,ss,ex,ms})
                                conc = zeros(MRSCont.nDatasets(1),length(names));
                                for kk = 1:MRSCont.nDatasets(1)
                                    conc(kk,:) = MRSCont.quantify.metab.(qtfyType){mm,kk,ss,ex,ms}(:,rr)';
                                end
                                % Save back to Osprey data container
                                if isfield(MRSCont, 'exclude')
                                    if~isempty(MRSCont.exclude)
                                        conc(MRSCont.exclude,:) = [];
                                    end
                                end
                                MRSCont.quantify.tables.metab.(qtfyType).(['Voxel_' num2str(rr)]){mm,ss,ex,ms}  = array2table(conc,'VariableNames',names);
                            end
                        end
                    end
                end
            end
        end
    else
        % Extract metabolite names from basisset
        for ms = 1: models
            for ex = 1 : experiments
                for ss = 1 : subspecs
                    for mm = 1: mmmodels
                        if (strcmp(qtfyType, 'amplMets') || strcmp(qtfyType, 'CRLB') || strcmp(qtfyType, 'indirect'))
                            names = MRSCont.quantify.names.metab{mm,ss,ex,ms};
                        else
                            names = {'h2oarea'};
                        end
                        for rr = 1  : voxels
                            if ~isempty(MRSCont.quantify.(qtfyType){mm,1,ss,ex,ms})
                                if ~strcmp(qtfyType, 'indirect')
                                    conc = zeros(MRSCont.nDatasets(1),length(names));
    
                                    for kk = 1:MRSCont.nDatasets(1)
                                        if (strcmp(qtfyType, 'h2oarea') || strcmp(qtfyType, 'CRLB'))
                                            conc(kk,:) = MRSCont.quantify.(qtfyType){mm,kk,ss,ex,ms}.metab(:,rr);
                                        else
                                            conc(kk,:) = MRSCont.quantify.(qtfyType){mm,kk,ss,ex,ms}.metab(:,rr)';
                                        end
                                    end
                                    % Save back to Osprey data container
                                    if isfield(MRSCont, 'exclude')
                                        if~isempty(MRSCont.exclude)
                                            conc(MRSCont.exclude,:) = [];
                                        end
                                    end
                                    MRSCont.quantify.tables.metab.(qtfyType).(['Voxel_' num2str(rr)]){mm,ss,ex,ms} = array2table(conc,'VariableNames',names);
                                else
                                    parameterNames = MRSCont.fit.results.metab{mm,1,ss,ex,ms}.Options{MRSCont.fit.results.metab{mm,1,ss,ex,ms}.step}.parametrizations.metAmpl.parameterNames;
                                    for ind  = 1 : length(parameterNames)
                                        for kk = 1:MRSCont.nDatasets(1)
                                                conc(kk,:) = MRSCont.quantify.(qtfyType){mm,kk,ss,ex,ms}.(parameterNames{ind})(:,rr)';
                                        end
                                        % Save back to Osprey data container
                                        if isfield(MRSCont, 'exclude')
                                            if~isempty(MRSCont.exclude)
                                                conc(MRSCont.exclude,:) = [];
                                            end
                                        end
                                        MRSCont.quantify.tables.metab.(qtfyType).(['Voxel_' num2str(rr)]){mm,ss,ex,ms}.(parameterNames{ind}) = array2table(conc,'VariableNames',names(1:length(MRSCont.quantify.(qtfyType){mm,kk,ss,ex},ms.(parameterNames{ind})(:,rr))));
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end
else
    % Extract metabolite names from basisset
    for ms = 1 : models
        for ex = 1 : experiments
            for ss = 1 : subspecs
                for mm = 1: mmmodels
                    for rr = 1  : voxels
                        if ~isempty(MRSCont.quantify.metab.(qtfyType){mm,1,ss,ex,ms})
                            names = {'GABA','Glu','Gln','Glx'};
                            if size(MRSCont.quantify.metab.(qtfyType){mm,1,ss,ex,ms},2) == 5
                                names = {'GABA','Glu','Gln','Glx','GABAplus'};
                            end
                            conc = zeros(MRSCont.nDatasets(1),length(names));
                            for kk = 1:MRSCont.nDatasets(1)
                                conc(kk,:) = MRSCont.quantify.metab.(qtfyType){mm,kk,ss,ex,ms}(rr,:)';
                            end
                            % Save back to Osprey data container
                            if isfield(MRSCont, 'exclude')
                                if~isempty(MRSCont.exclude)
                                    conc(MRSCont.exclude,:) = [];
                                end
                            end
                            MRSCont.quantify.tables.metab.(qtfyType).(['Voxel_' num2str(rr)]){mm,ss,ex,ms}  = array2table(conc,'VariableNames',names);
                        end
                    end
                end
            end
        end
    end
end
end
%%% Function to create metabolite overview in MATLAB table format %%%
