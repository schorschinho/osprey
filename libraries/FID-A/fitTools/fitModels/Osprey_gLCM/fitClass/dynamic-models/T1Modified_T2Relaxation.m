%%  T1Modified_T2Relaxation
%   This is an Osprey dynamic-models function. This function can be
%   specified in the DynamicModelJson field in the model procedure json. It
%   has to have a forward model and a jacobian with the reparameterized
%   model relation along the indirect dimension
%   
%   This function models T2 relaxation along multi-TE dynamics and
%   includes correction factors for T1 effects at long TE. Equations were 
%   adapted from the following publications:
%       Gasparovic et. al 2009:   https://doi.org/10.1002/mrm.2206
%       Lin et. al 1984:          https://doi.org/10.1002/mrm.1910010307
%
%   USAGE:
%       Specify this in the extra.DynamicModelJson field in the model
%       procedure
%
%   AUTHOR:
%       Dr. Christopher Davies-Jenkins (Johns Hopkins University, 2026-02-10)
%       cdavies9@jhmi.edu
%
%   CREDITS:
%       This code is based on numerous functions from the FID-A toolbox by
%       Dr. Jamie Near (McGill University)
%       https://github.com/CIC-methods/FID-A
%       Simpson et al., Magn Reson Med 77:23-33 (2017)

function fh = T1Modified_T2Relaxation
%% Handle set up for optimizer

    fh.fun = @T1ModT2Decay;         % Forward model
    fh.jac = @T1ModT2DecayJac;      % Jacobian
end

function prediction = T1ModT2Decay(x, modulator)
%%  Calculate forward model
    
    Ampl       = x(1,:);                    % Define amplitude from 2D vector
    T2Decay    = x(2,:);                    % Define T2 decay from 2D vector
    T1Decay    = x(3,:);                    % Define T1 decay from 2D vector

    TE = modulator(1:length(modulator)/2);      % echo time
    TR = modulator(1+length(modulator)/2:end);  % repetition time
    
    prediction = zeros(length(modulator)/2,length(Ampl));
    for JJ=1:length(modulator)/2
        D2 = exp(- TE(JJ) ./ T2Decay);
        D1 = 1 - 2*exp(-(TR(JJ)-3/4.*TE(JJ))./T1Decay) + 2*exp(-(TR(JJ)-1/4.*TE(JJ))./T1Decay) - exp(-TR(JJ)./T1Decay);     % T1 correction
        prediction(JJ,:) = Ampl.*D2.*D1;
    end
end

function [jac] = T1ModT2DecayJac(x, modulator)
%%  Calculate jacobian
    Ampl       = x(1,:);                    % Define amplitude from 2D vector
    T2Decay    = x(2,:);                    % Define T2 decay from 2D vector
    T1Decay    = x(3,:);                    % Define T1 decay from 2D vector

    TE = modulator(1:length(modulator)/2);      % echo time
    TR = modulator(1+length(modulator)/2:end);  % repetition time
    
    dYdAmpl = zeros(length(modulator)/2,length(Ampl));
    dYdT2 = dYdAmpl;
    dYdT1 = dYdAmpl;
    for JJ = 1:length(modulator)/2
        D2 = exp(- TE(JJ) ./ T2Decay);
        D1 = 1 - 2*exp(-(TR(JJ)-3/4.*TE(JJ))./T1Decay) + 2*exp(-(TR(JJ)-1/4.*TE(JJ))./T1Decay) - exp(-TR(JJ)./T1Decay);     % T1 correction

        dYdAmpl(JJ,:) = D2.*D1;
        dYdT2(JJ,:)   = Ampl.*D2.*D1.*TE(JJ)./(T2Decay.^2);
        dYdT1(JJ,:)   = Ampl .* D2 .* (...
            -2*exp(-(TR(JJ)-3/4.*TE(JJ))./T1Decay) .*  (TR(JJ)-3/4*TE(JJ))./(T1Decay.^2) ...
            + 2*exp(-(TR(JJ)-1/4.*TE(JJ))./T1Decay) .* (TR(JJ)-1/4*TE(JJ))./(T1Decay.^2)...
            - exp(-TR(JJ)./T1Decay) .* TR(JJ)./(T1Decay.^2) );
    end
    
    jac = cat(3,dYdAmpl,dYdT2,dYdT1);           % Concatenate lines to generate jacobian
    jac = squeeze(jac);                         % Remove zero dimensions
end