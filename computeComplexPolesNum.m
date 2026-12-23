function [polesNum,poles] = computeComplexPolesNum(frequency, sparameter, magLimit, proportionalLimit)
%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: Compute complex poles and complex poles num.
%%% Input parameters: 
%%%     frequency           ----    The frequency of Scattering parameter.
%%%     sparameter          ----    Scattering parameter.
%%%     magLimit            ----    The peak of more than magLimit that is valid.
%%%     proportionalLimit   ----    The average value of the two lines at
%%%                                 the peak accounts for the proportion of the current curve's amplitude.
%%% Output parameters:
%%%     polesNum            ----    The num of pole.
%%%     poles               ----    Poles.
%%%%%%%%%%%%%%%%%%

if nargin < 4
    proportionalLimit = 1e-2;
end

if nargin < 3
    magLimit = 1e-2;
end

poles = [];
polesIdnex = [];



numPorts = size(sparameter, 1);
frequencyNum = length(frequency);


for i = 1:numPorts
    for j = 1:numPorts

        for freq = 2:frequencyNum-1
            if ( (abs(real(sparameter(i,j,freq)) - real(sparameter(i,j,freq-1))) + abs(real(sparameter(i,j,freq)) - real(sparameter(i,j,freq+1))))/2 / abs(max(real(sparameter(i,j,:))) - min(real(sparameter(i,j,:)))) > proportionalLimit && ...
                    (real(sparameter(i,j,freq)) - real(sparameter(i,j,freq-1)))/(frequency(freq) - frequency(freq-1)) * (real(sparameter(i,j,freq)) - real(sparameter(i,j,freq+1)))/(frequency(freq) - frequency(freq+1)) < 0 && ...
                    abs(real(sparameter(i,j,freq))) > magLimit)
                poles = [poles,real(sparameter(i,j,freq))+1j*2*pi*frequency(freq)];
                polesIdnex = [polesIdnex, freq];
            end
            if  ( (abs(imag(sparameter(i,j,freq)) - imag(sparameter(i,j,freq-1))) + abs(imag(sparameter(i,j,freq)) - imag(sparameter(i,j,freq+1))))/2 / abs(max(imag(sparameter(i,j,:))) - min(imag(sparameter(i,j,:)))) > proportionalLimit && ...
                    (imag(sparameter(i,j,freq)) - imag(sparameter(i,j,freq-1)))/(frequency(freq) - frequency(freq-1)) * (imag(sparameter(i,j,freq)) - imag(sparameter(i,j,freq+1)))/(frequency(freq) - frequency(freq+1)) < 0 && ...
                    abs(imag(sparameter(i,j,freq))) > magLimit)
                poles = [poles,imag((sparameter(i,j,freq)))+1j*2*pi*frequency(freq)];
                polesIdnex = [polesIdnex, freq];
            end
        end

    end
end


%%%%%%%Choose one of these two methods.

% polesNum = length(poles);
% poles = sort(poles,'ascend');

polesNum = length(unique(polesIdnex));
poles = unique(polesIdnex);
poles = sort(poles,'ascend');

end