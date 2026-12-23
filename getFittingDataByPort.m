function fittingData = getFittingDataByPort(numPorts,frequency,polesAll,residueAll,proportional,constant)
%UNTITLED3 此处显示有关此函数的摘要
%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: get S parameter by poles,residue,proportional,constant.this is fitting according to the port.
%%% Input parameters:
%%%     numPorts            ----    Port num of scattering parameters.
%%%     frequency           ----    Frequency to be calculated.
%%%     polesAll            ----    The poles of all port.
%%%     residueAll          ----    The residue of all port.
%%%     proportional        ----    The proportional of all port.
%%%     constant            ----    The constant of all port.
%%% Output parameters:
%%%     fittingData         ----    S-parameters calculated based on the input frequency.
%%%%%%%%%%%%%%%%%%

frequencyNum = length(frequency);
s = 1j*2*pi*frequency;
%%%when the s of fitting is the form below.
% s = 1e-2*2*pi*frequency + 1j*2*pi*frequency;
tolImagEqualZero  = 1e-10;
SFit = zeros(numPorts,numPorts,frequencyNum);

for i = 1:numPorts
    for j = 1:numPorts
        poles = polesAll{(i - 1)*numPorts + j}';
        residue = residueAll{(i - 1)*numPorts + j}';
        for freq = 1:frequencyNum

            for polesIndex = 1:size(poles,1)
                if abs(imag(poles(polesIndex)))<tolImagEqualZero
                    SFit(i,j,freq) = SFit(i,j,freq) + residue(polesIndex)/(s(freq) - poles(polesIndex));
                else
                    SFit(i,j,freq) = SFit(i,j,freq) + residue(polesIndex)/(s(freq) - poles(polesIndex)) + conj(residue(polesIndex))/(s(freq) - conj(poles(polesIndex)));
                end
            end

            if ~isempty(constant)
                SFit(i,j,freq) = SFit(i,j,freq) + constant((i-1)*numPorts+j);
            end

            if ~isempty(proportional)
                SFit(i,j,freq) = SFit(i,j,freq) + s(freq) * proportional((i-1)*numPorts+j);
            end
        end
    end
end

fittingData = SFit;


end