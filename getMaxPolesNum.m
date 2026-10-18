%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: get real pole num and complex pole num.
%%%%%%%%%%%%%%%%%%
function [realPolesNum,complexPolesNum] = getMaxPolesNum(frequency,sparameter)

    numPorts = size(sparameter,1);

    minPeakDistance = length(frequency)*0.01;
    dataLimit = 0.01;
    resonanceFrequency = [];
    for row = 1:numPorts
        for col = 1:numPorts
            threshold = abs(abs(max(real(squeeze(sparameter(row,col,:))))) - abs(min(real(squeeze(sparameter(row,col,:))))))*dataLimit;
            [peaks, peaksIndex] = findpeaks(real(squeeze(sparameter(row,col,:))), "Threshold",threshold, "MinPeakDistance",minPeakDistance);
            if ~isempty(peaksIndex)
                resonanceFrequency = [resonanceFrequency; peaksIndex];
            end

            threshold = abs(abs(max(-real(squeeze(sparameter(row,col,:))))) - abs(min(-real(squeeze(sparameter(row,col,:))))))*dataLimit;
            [peaks, peaksIndex] = findpeaks(-real(squeeze(sparameter(row,col,:))), "Threshold",threshold, "MinPeakDistance",minPeakDistance);
            if ~isempty(peaksIndex)
                resonanceFrequency = [resonanceFrequency; peaksIndex];
            end

            threshold = abs(abs(max(imag(squeeze(sparameter(row,col,:))))) - abs(min(imag(squeeze(sparameter(row,col,:))))))*dataLimit;
            [peaks, peaksIndex] = findpeaks(imag(squeeze(sparameter(row,col,:))), "Threshold",threshold, "MinPeakDistance",minPeakDistance);
            if ~isempty(peaksIndex)
                resonanceFrequency = [resonanceFrequency; peaksIndex];
            end

            threshold = abs(abs(max(-imag(squeeze(sparameter(row,col,:))))) - abs(min(-imag(squeeze(sparameter(row,col,:))))))*dataLimit;
            [peaks, peaksIndex] = findpeaks(-imag(squeeze(sparameter(row,col,:))), "Threshold",threshold, "MinPeakDistance",minPeakDistance);
            if ~isempty(peaksIndex)
                resonanceFrequency = [resonanceFrequency; peaksIndex];
            end
        end
    end

    resonanceFrequency = unique(resonanceFrequency,"stable");

    complexPolesNum = length(resonanceFrequency);
    realPolesNum = numPorts * numPorts;
end