function fittingData = getFittingData(numPorts,frequency,poles,residue,proportional,constant)
%UNTITLED3 此处显示有关此函数的摘要
%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: get S parameter by poles,residue,proportional,constant.this is fitting according to the matrix.
%%% Input parameters:
%%%     numPorts            ----    Port num of scattering parameters.
%%%     frequency           ----    Frequency to be calculated.
%%%     poles               ----    The poles of matrix.
%%%     residue             ----    The residue of matrix.
%%%     proportional        ----    The proportional of matrix.
%%%     constant            ----    The constant of matrix.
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
        for freq = 1:frequencyNum
            for polesIndex = 1:length(poles)
                if abs(imag(poles(polesIndex)))<tolImagEqualZero
                    SFit(i,j,freq) = SFit(i,j,freq) + residue((i-1)*numPorts+j,polesIndex)/(s(freq) - poles(polesIndex));
                else
                    SFit(i,j,freq) = SFit(i,j,freq) + residue((i-1)*numPorts+j,polesIndex)/(s(freq) - poles(polesIndex)) + conj(residue((i-1)*numPorts+j,polesIndex))/(s(freq) - conj(poles(polesIndex)));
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