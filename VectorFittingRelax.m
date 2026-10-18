function [poles,residue,proportional,constant, vfError] = VectorFittingRelax(vectorFittingParameter)
%UNTITLED 此处显示有关此函数的摘要
%   此处显示详细说明

numPorts = vectorFittingParameter.numPorts;
frequency = vectorFittingParameter.frequency;
sparameter = vectorFittingParameter.sparameter;
realPolesNum = vectorFittingParameter.realPolesNum;
complexPolesnum = vectorFittingParameter.complexPolesnum;
complexPolesRealCoefficient = vectorFittingParameter.complexPolesRealCoefficient;
isComputeComplexPoles = vectorFittingParameter.isComputeComplexPoles;
dataPrecision = vectorFittingParameter.dataPrecision;
isProportional = vectorFittingParameter.isProportional;
isConstant = vectorFittingParameter.isConstant;
isNormalFrequency = vectorFittingParameter.isNormalFrequency;
iterationNum = vectorFittingParameter.iterationNum;
error = vectorFittingParameter.fittingError;
isWeight = vectorFittingParameter.isWeight;
isDirectComputePoles = vectorFittingParameter.isDirectComputePoles;
isEnforcePolesStable = vectorFittingParameter.isEnforcePolesStable;
isRelax = vectorFittingParameter.isRelax;




frequencyNum = length(frequency);

sparameterAllPort = zeros(numPorts*numPorts, frequencyNum);

weightAllSparameter = zeros(numPorts*numPorts, frequencyNum);

for i = 1:numPorts
    for j = 1:numPorts
        sparameterAllPort((i-1)*numPorts+j,:) = sparameter(i,j,:);
    end
end

for i = 1:numPorts
    for j = 1:numPorts
        for freq = 1:frequencyNum
            weightAllSparameter((i-1)*numPorts+j,freq) = abs(sparameter(i,j,freq));
            % weightAllSparameter((i-1)*numPorts+j,freq) =   1/   frequency(freq);
            % weightAllSparameter((i-1)*numPorts+j,freq) =   frequency(freq);
            % weightAllSparameter((i-1)*numPorts+j,freq) =   1/   sqrt(frequency(freq));
            % weightAllSparameter((i-1)*numPorts+j,freq) =   1/(norm(sparameter(:,:,freq)));
        end
    end
end



fmin = frequency(1);
fmax = frequency(frequencyNum);
realPoles = 2*pi*linspace(fmin,fmax,realPolesNum);



if isComputeComplexPoles

    minPeakDistance = length(frequency)*0.1;
    dataLimit = 0.05;

    resonanceFrequency = [];
    resonancePeakValue = [];
    for index = 1:numPorts*numPorts
        threshold = abs(abs(max(real(squeeze(sparameterAllPort(index,:))))) - abs(min(real(squeeze(sparameterAllPort(index,:))))))*dataLimit;
        [peaks, peaksIndex] = findpeaks(real(sparameterAllPort(index,:)),frequency, "Threshold",threshold, "MinPeakDistance",minPeakDistance);
        if ~isempty(peaksIndex)
            resonanceFrequency = [resonanceFrequency, peaksIndex.'];
            resonancePeakValue = [resonancePeakValue, peaks];
        end

        threshold = abs(abs(max(-real(squeeze(sparameterAllPort(index,:))))) - abs(min(-real(squeeze(sparameterAllPort(index,:))))))*dataLimit;
        [peaks, peaksIndex] = findpeaks(-real(sparameterAllPort(index,:)),frequency, "Threshold",threshold, "MinPeakDistance",minPeakDistance);
        if ~isempty(peaksIndex)
            resonanceFrequency = [resonanceFrequency, peaksIndex.'];
            resonancePeakValue = [resonancePeakValue, peaks];
        end

        threshold = abs(abs(max(imag(squeeze(sparameterAllPort(index,:))))) - abs(min(imag(squeeze(sparameterAllPort(index,:))))))*dataLimit;
        [peaks, peaksIndex] = findpeaks(imag(sparameterAllPort(index,:)),frequency, "Threshold",threshold, "MinPeakDistance",minPeakDistance);
        if ~isempty(peaksIndex)
            resonanceFrequency = [resonanceFrequency, peaksIndex.'];
            resonancePeakValue = [resonancePeakValue, peaks];
        end

        threshold = abs(abs(max(-imag(squeeze(sparameterAllPort(index,:))))) - abs(min(-imag(squeeze(sparameterAllPort(index,:))))))*dataLimit;
        [peaks, peaksIndex] = findpeaks(-imag(sparameterAllPort(index,:)),frequency, "Threshold",threshold, "MinPeakDistance",minPeakDistance);
        if ~isempty(peaksIndex)
            resonanceFrequency = [resonanceFrequency, peaksIndex.'];
            resonancePeakValue = [resonancePeakValue, peaks];
        end
    end

    % resonanceFrequency = unique(resonanceFrequency,"stable");
    % resonancePeakValue = unique(resonancePeakValue,"stable");
    % resonancePeakValue = sort(resonancePeakValue, 'descend');
    % resonancePeakValue = resonancePeakValue(1:length(resonanceFrequency));



    mapPeakValueFrequecny = containers.Map(abs(resonancePeakValue), resonanceFrequency);

    keysArray = cell2mat(keys(mapPeakValueFrequecny));

    % 按key值从大到小排序
    [sortedKeys, sortIdx] = sort(keysArray, 'descend');

    % 创建新的有序Map（如果需要保持排序）

    valueSort = [];
    for i = 1:length(sortedKeys)
        key = sortedKeys(i);
        valueSort = [valueSort, (mapPeakValueFrequecny(key))];
    end
    sortedMap = containers.Map(sortedKeys, valueSort);

    resonanceFrequency = cell2mat(values(sortedMap));
    resonancePeakValue = sortedKeys;




    % mapFrequecnyPeakValue = containers.Map(resonanceFrequency, resonancePeakValue);
    % 
    % keysArray = cell2mat(keys(mapFrequecnyPeakValue));
    % 
    % % 按key值从大到小排序
    % [sortedKeys, sortIdx] = sort(keysArray);
    % 
    % % 创建新的有序Map（如果需要保持排序）
    % 
    % valueSort = [];
    % for i = 1:length(sortedKeys)
    %     key = sortedKeys(i);
    %     valueSort = [valueSort, (mapFrequecnyPeakValue(key))];
    % end
    % sortedMap = containers.Map(sortedKeys, valueSort);
    % 
    % resonanceFrequencySortFreq = cell2mat(keys(sortedMap));
    % resonancePeakValueSortFreq = cell2mat(values(sortedMap));







    % resonanceFrequencyUse = [resonanceFrequency(1)];
    % resonancePeakValueUse = [resonancePeakValue(1)];
    % 
    % for index = 1:length(resonanceFrequency)
    %     isSkip = false;
    %     for indexUse = 1:length(resonanceFrequencyUse)
    %         if abs(resonanceFrequencyUse(indexUse) - resonanceFrequency(index)) < 1e8
    %             isSkip = true;
    %             break;
    %         end
    %     end
    % 
    %     if ~isSkip
    %         resonanceFrequencyUse = [resonanceFrequencyUse, resonanceFrequency(index)];
    %         resonancePeakValueUse = [resonancePeakValueUse, resonancePeakValue(index)];
    %     end
    % end



    % if length(resonancePeakValue) > complexPolesnum
    %     resonancePeakValue = resonancePeakValue(1:complexPolesnum);
    %     resonanceFrequency = resonanceFrequency(1:complexPolesnum);
    % 
    %     % resonancePeakValue = resonancePeakValueUse(1:complexPolesnum);
    %     % resonanceFrequency = resonanceFrequencyUse(1:complexPolesnum);
    % 
    %     % resonancePeakValue = [resonancePeakValue(1:complexPolesnum/3*2), resonancePeakValueSortFreq(1:complexPolesnum/3)];
    %     % resonanceFrequency = [resonanceFrequency(1:complexPolesnum/3*2), resonanceFrequencySortFreq(1:complexPolesnum/3)];
    % end

    % polesNumIndex = 1;
    % for index = 1:length(resonancePeakValue)
    %     if abs(resonancePeakValue(index)) <= dataPrecision
    %         polesNumIndex = index;
    %         break;
    %     end
    % end
    % resonancePeakValue = resonancePeakValue(1:polesNumIndex);
    % resonanceFrequency = resonanceFrequency(1:polesNumIndex);


    mapPeakValueFrequecny = containers.Map(resonanceFrequency, resonanceFrequency);

    resonanceFrequency = cell2mat(keys(mapPeakValueFrequecny));
    resonancePeakValue = cell2mat(values(mapPeakValueFrequecny));


    % temp = resonancePeakValue + 1j * resonanceFrequency;
    % 
    % temp = unique(temp,"stable");
    % 
    % resonanceFrequency = imag(temp);
    % resonancePeakValue = real(temp);

    % complexPoles = complexPolesRealCoefficient*2*pi*resonanceFrequency + 1j*2*pi*resonanceFrequency;
    complexPoles = -abs(resonancePeakValue)*1e9 + 1j*2*pi*resonanceFrequency;
    % complexPoles = [];
    % for index = 1:length(resonancePeakValue)
    %     % complexPoles = [complexPoles, -abs(resonancePeakValue(index))*2*pi*resonanceFrequency(index) + 1j*2*pi*resonanceFrequency(index)];
    %     complexPoles = [complexPoles, resonancePeakValue(index)*2*pi*resonanceFrequency(index) + 1j*2*pi*resonanceFrequency(index)];
    % end
    
else
    complexPoles = complexPolesRealCoefficient*2*pi*linspace(fmin,fmax,complexPolesnum) + 1j*2*pi*linspace(fmin,fmax,complexPolesnum);
end


poles = [realPoles,complexPoles];

s = 1j*2*pi*frequency;
% s = complexPolesRealCoefficient*2*pi*frequency + 1j*2*pi*frequency;


frequencyAverage = mean(frequency);
if isNormalFrequency
    poles = poles/frequencyAverage;
    s = s/frequencyAverage;
end



weightByFrequency = zeros(1,frequencyNum);
weightExtra = 0;
if isWeight
    for  freq = 1:frequencyNum
         temp = abs(sparameterAllPort(:,freq)).^2;
         weightByFrequency(freq) = sum(temp(:));
    end
    weightByFrequency = sqrt(weightByFrequency);

    for freq = 1:frequencyNum
        for row = 1:numPorts * numPorts
            weightExtra = weightExtra + (abs(sparameterAllPort(row,freq)) * weightByFrequency(freq)) ^ 2;
        end
    end
    weightExtra = sqrt(weightExtra)/frequencyNum/numPorts/numPorts;
end

weightByPort = zeros(numPorts*numPorts);

    for  port = 1:numPorts*numPorts
         temp = abs(sparameterAllPort(port,:)).^2;
         weightByPort(port) = sum(temp(:));
    end



currentIterationNum = 1;

while iterationNum


    tolImagEqualZero = 1e-10;  % 设置容差判断是否小于0


    if ~isDirectComputePoles
        
        realPolesIndexInPoles = find(abs(imag(poles)) <= tolImagEqualZero);
        complexPolesIndexInPoles = find(abs(imag(poles)) > tolImagEqualZero);

        AColNum = length(realPolesIndexInPoles) + 2*length(complexPolesIndexInPoles);
        if isRelax
            ADeltaColNum = AColNum + 1;
        else
            ADeltaColNum = AColNum;
        end
        
        if isProportional
            AColNum = AColNum + 1;
            proportionalIndexInA = AColNum;
        end
        if isConstant
            AColNum = AColNum + 1;
            constantIndexInA = AColNum;
        end



        realPolesIndexInA = 1:length(realPolesIndexInPoles);
        temp = 1:length(complexPolesIndexInPoles);
        complexPolesRealIndexInA = length(realPolesIndexInPoles)-1 + 2*temp;
        complexPolesImagIndexInA = complexPolesRealIndexInA + 1;

        A = zeros(numPorts*numPorts, frequencyNum, AColNum + ADeltaColNum);


        realPolesCoefficient = zeros(frequencyNum,length(realPolesIndexInPoles));
        for freqIndex = 1:frequencyNum
            for index = 1:length(realPolesIndexInPoles)
                realPolesCoefficient(freqIndex,index) = 1 / (s(freqIndex) - poles(realPolesIndexInPoles(index)));
            end
        end

        complexPolesCoefficientReal = zeros(frequencyNum,length(complexPolesIndexInPoles));
        complexPolesCoefficientImag = zeros(frequencyNum,length(complexPolesIndexInPoles));
        for freqIndex = 1:frequencyNum
            for index = 1:length(complexPolesIndexInPoles)
                complexPolesCoefficientReal(freqIndex,index) = 1 / (s(freqIndex) - poles(complexPolesIndexInPoles(index))) + 1 / (s(freqIndex) - conj(poles(complexPolesIndexInPoles(index)))) ;
                complexPolesCoefficientImag(freqIndex,index) = 1j / (s(freqIndex) - poles(complexPolesIndexInPoles(index))) - 1j / (s(freqIndex) - conj(poles(complexPolesIndexInPoles(index)))) ;
            end
        end





        for portIndex = 1:numPorts*numPorts
            for freqIndex = 1:frequencyNum
                for coeffIndex = 1:length(realPolesIndexInA)
                    A(portIndex,freqIndex,realPolesIndexInA(coeffIndex)) = realPolesCoefficient(freqIndex,coeffIndex);
                end
                for coeffIndex = 1:length(complexPolesRealIndexInA)
                    A(portIndex,freqIndex,complexPolesRealIndexInA(coeffIndex)) = complexPolesCoefficientReal(freqIndex,coeffIndex);
                end
                for coeffIndex = 1:length(complexPolesImagIndexInA)
                    A(portIndex,freqIndex,complexPolesImagIndexInA(coeffIndex)) = complexPolesCoefficientImag(freqIndex,coeffIndex);
                end

                if isProportional
                    A(portIndex,freqIndex,proportionalIndexInA) = s(freqIndex);
                end
                if isConstant
                    A(portIndex,freqIndex,constantIndexInA) = 1;
                end



                for coeffIndex = 1:length(realPolesIndexInA)
                    A(portIndex,freqIndex,AColNum + realPolesIndexInA(coeffIndex)) = -1*sparameterAllPort(portIndex,freqIndex)*realPolesCoefficient(freqIndex,coeffIndex);
                end
                for coeffIndex = 1:length(complexPolesRealIndexInA)
                    A(portIndex,freqIndex,AColNum + complexPolesRealIndexInA(coeffIndex)) =  -1*sparameterAllPort(portIndex,freqIndex)*complexPolesCoefficientReal(freqIndex,coeffIndex);
                end
                for coeffIndex = 1:length(complexPolesImagIndexInA)
                    A(portIndex,freqIndex,AColNum + complexPolesImagIndexInA(coeffIndex)) =  -1*sparameterAllPort(portIndex,freqIndex)*complexPolesCoefficientImag(freqIndex,coeffIndex);
                end

                if isRelax
                    A(portIndex,freqIndex,end) = -1 * sparameterAllPort(portIndex,freqIndex);
                end
                

                % if isWeight
                %     for k = 1:size(A, 3)
                %         % A(portIndex, freqIndex, k) = A(portIndex, freqIndex, k) * weightByFrequency(freqIndex);
                %         A(portIndex, freqIndex, k) = A(portIndex, freqIndex, k) * weightByPort(portIndex);
                %     end
                % end
            end
        end


        
        

        if isWeight
            for portIndex = 1:numPorts*numPorts
                for freqIndex = 1:frequencyNum
                    A(portIndex,freqIndex,:) = A(portIndex,freqIndex,:) * weightAllSparameter(portIndex,freqIndex);
                end
            end
        end


        % ARealImag = [real(A);imag(A)];

        ARealImag = cat(2, real(A), imag(A));
        % 
        RSize = min([frequencyNum,AColNum + ADeltaColNum]);
        % RSize = ADeltaColNum;
        % 
        % 
        ATemp = zeros(numPorts*numPorts, RSize,  RSize);
        for index = 1:size(ARealImag,1)
            [Q, R] = qr(squeeze(ARealImag(index,:,:)));
            ATemp(index,:,:) = R(1:RSize, size(R,2) - RSize + 1:end);
            % ATemp(index,:,:) = R(AColNum+1:AColNum + ADeltaColNum, size(R,2) - RSize + 1:end);
        end


        % AReshape = reshape(A, [], size(A, 3));
        % AReshape = reshape(A,numPorts*numPorts*frequencyNum, AColNum + ADeltaColNum);
        AReshape = reshape(ATemp,numPorts*numPorts*size(ATemp, 2),  RSize);



        



        % 
        % [Q, R] = qr(AReshape);
        % 
        % AReshape = R(numPorts*numPorts*frequencyNum + 1 - ADeltaColNum:end,AColNum + 1:end);



        % [U, S, V] = svd(AReshape);


        % threshold = 1e-1 * max(diag(S));
        % % threshold = 1e-3;
        % k = sum(diag(S) > threshold);
        % 
        % U_k = U(:, 1:k);
        % S_k = S(1:k, 1:k);
        % V_k = V(:, 1:k);
        % AReshape = U_k * S_k * V_k';





        % sparameterAllPortSum = abs(sparameterAllPort).^2;
        % % newWeight = sqrt(sum(sparameterAllPortSum(:)))/frequencyNum;
        % newWeight = sqrt(sum(sparameterAllPortSum(:))/frequencyNum);

        if isRelax
            if isWeight
                newWeight = (norm(sparameterAllPort.*weightAllSparameter)/frequencyNum);
            else
                newWeight = (norm(sparameterAllPort)/frequencyNum);
            end

            % AReshapeRealImag = [real(AReshape);imag(AReshape)];
            AReshapeRealImag = (AReshape);
            AReshapeRealImagRelax = zeros(size(AReshapeRealImag,1)+1,size(AReshapeRealImag,2));
            AReshapeRealImagRelax(1:end-1,:) = AReshapeRealImag;

            % AReshapeRealImagRelax(end,:) = frequencyNum * newWeight;

            % tempRealsparameterAllPort = real(sparameterAllPort);
            % AReshapeRealImagRelax(end,:) = sum(tempRealsparameterAllPort(:)) * newWeight;



            AReshapeRealImagRelax(end,AColNum + realPolesIndexInA) = sum(abs(realPolesCoefficient));
            AReshapeRealImagRelax(end,AColNum + complexPolesRealIndexInA) = sum(abs(complexPolesCoefficientReal));
            AReshapeRealImagRelax(end,AColNum + complexPolesImagIndexInA) = sum(abs(complexPolesCoefficientImag));
            AReshapeRealImagRelax(end,end) = frequencyNum;

            AReshapeRealImagRelax(end,:) = AReshapeRealImagRelax(end,:)* newWeight;

            
 
                % for coeffIndex = 1:length(realPolesIndexInA)
                %     A(portIndex,freqIndex,realPolesIndexInA(coeffIndex)) = realPolesCoefficient(freqIndex,coeffIndex);
                % 
                % 
                % end
                % for coeffIndex = 1:length(complexPolesRealIndexInA)
                %     A(portIndex,freqIndex,complexPolesRealIndexInA(coeffIndex)) = complexPolesCoefficientReal(freqIndex,coeffIndex);
                % end
                % for coeffIndex = 1:length(complexPolesImagIndexInA)
                %     A(portIndex,freqIndex,complexPolesImagIndexInA(coeffIndex)) = complexPolesCoefficientImag(freqIndex,coeffIndex);
                % end
            
        else
            AReshapeRealImag = (AReshape);
            AReshapeRealImagRelax = [real(AReshape);imag(AReshape)];
        end
        

        % b = zeros(size(AReshapeRealImag,1),1);
        % b = reshape(sparameterAllPort,size(sparameterAllPort,1) * size(sparameterAllPort,2),1);
        b = zeros(size(AReshapeRealImag,1),1);

        if isRelax
            bRelax = zeros(size(b,1)+1,size(b,2));
            % tempRealsparameterAllPort = real(sparameterAllPort);
            % bRelax(end) = sum(tempRealsparameterAllPort(:)) * newWeight;
               

            if isWeight
                newWeight = (norm(sparameterAllPort.*weightAllSparameter)/frequencyNum);
            else
                newWeight = (norm(sparameterAllPort)/frequencyNum);
            end
            bRelax(end) = frequencyNum* newWeight; 

            % tempB = sum(real(realPolesCoefficient(:)))+sum(real(complexPolesCoefficientReal(:)))+sum(real(complexPolesCoefficientImag(:)));
            % % bRelax(end,AColNum + realPolesIndexInA) = sum(real(realPolesCoefficient));
            % % AReshapeRealImagRelax(end,AColNum + complexPolesRealIndexInA) = sum(real(complexPolesCoefficientReal));
            % % AReshapeRealImagRelax(end,AColNum + complexPolesImagIndexInA) = sum(real(complexPolesCoefficientImag));
            % % AReshapeRealImagRelax(end,end) = 1;
            % bRelax(end, :) = tempB;
            % bRelax(end, :) = bRelax(end,:) * newWeight;


            
        else
            bRelax = zeros(size(b,1),size(b,2));
            sparameterAllPortReshape = reshape(sparameterAllPort,size(sparameterAllPort, 1)*size(sparameterAllPort, 2), 1);
            bRelax = [real(sparameterAllPortReshape);imag(sparameterAllPortReshape)];
        end
        

        if isWeight
            % bRelax(end) = bRelax(end) * weightExtra;
        end





        scaleColFactor = zeros(size(AReshapeRealImagRelax, 2),size(AReshapeRealImagRelax, 2));
        for col = 1:size(AReshapeRealImagRelax, 2)
            scaleColFactor(col,col) = norm(AReshapeRealImagRelax(:,col));
            AReshapeRealImagRelax(:,col) = AReshapeRealImagRelax(:,col)/scaleColFactor(col,col);
        end






        condAReshapeRealImagRelax = cond(AReshapeRealImagRelax);
        disp(["1: ", condAReshapeRealImagRelax]);


        % [U, S, V] = svd(AReshapeRealImagRelax);
        % 
        % 
        % threshold = 1e-2 * max(diag(S));
        % k = sum(diag(S) > threshold);
        % 
        % U_k = U(:, 1:k);
        % S_k = S(1:k, 1:k);
        % V_k = V(:, 1:k);
        % AReshapeRealImagRelax = U_k * S_k * V_k';

        condAReshapeRealImagRelax = cond(AReshapeRealImagRelax);
        disp(["1: ", condAReshapeRealImagRelax]);

        % for row = 1:size(AReshapeRealImagRelax,1)
        %     AReshapeRealImagRelax(row,:) = AReshapeRealImagRelax(row,:) / sum(abs(AReshapeRealImagRelax(row,:)));
        %     bRelax(row) = bRelax(row) / sum(abs(AReshapeRealImagRelax(row,:)));
        % end



        % x = linsolve(AReshapeRealImagRelax,bRelax);
        % x = AReshapeRealImagRelax\bRelax;
        % x = pinv(AReshapeRealImagRelax)*bRelax;
        % x = lsqminnorm(AReshapeRealImagRelax, bRelax);
        x = robustfit(AReshapeRealImagRelax, bRelax, 'huber', [], 'off');
        % x = lsqr(AReshapeRealImagRelax, bRelax);

        x = scaleColFactor \ x;



        if isRelax
            % deltaC = x(1:end-1);
            deltaC = x(AColNum + 1:end-1);
            deltaD = x(end);
            if abs(deltaD) < 1e-8
                deltaD = 1e-8 * deltaD/abs(deltaD);
            end
        else
            deltaC = x(1:end);
            % deltaC = x(AColNum + 1:end-1);
            deltaD = 1;
        end

        AH = zeros(length(deltaC),length(deltaC));
        bH = zeros(length(deltaC),1);

        for index = 1:length(realPolesIndexInA)
            AH(realPolesIndexInA(index),realPolesIndexInA(index)) = real(poles(realPolesIndexInPoles(index)));
            bH(realPolesIndexInA(index)) = 1;
        end

        for index1 = 1:length(complexPolesRealIndexInA)
            for index2 = 1:length(complexPolesRealIndexInA)
                AH(complexPolesRealIndexInA(index1),complexPolesRealIndexInA(index2)) = real(poles(complexPolesIndexInPoles(index2)));
            end
            for index2 = 1:length(complexPolesImagIndexInA)
                AH(complexPolesRealIndexInA(index1),complexPolesImagIndexInA(index2)) = imag(poles(complexPolesIndexInPoles(index2)));
            end
        end
        for index1 = 1:length(complexPolesImagIndexInA)
            for index2 = 1:length(complexPolesRealIndexInA)
                AH(complexPolesImagIndexInA(index1),complexPolesRealIndexInA(index2)) = -1*imag(poles(complexPolesIndexInPoles(index2)));
            end
            for index2 = 1:length(complexPolesImagIndexInA)
                AH(complexPolesImagIndexInA(index1),complexPolesImagIndexInA(index2)) = real(poles(complexPolesIndexInPoles(index2)));
            end
        end

        for index1 = 1:length(complexPolesRealIndexInA)
            bH(complexPolesRealIndexInA(index1)) = 2;
        end

        for index2 = 1:length(complexPolesImagIndexInA)
            bH(complexPolesImagIndexInA(index2)) = 0;
        end
        H = AH-bH.' .* deltaC/deltaD;



        
        % H = zeros(length(deltaC),length(deltaC));
        % 
        % 
        % for index = 1:length(realPolesIndexInA)
        %     H(realPolesIndexInA(index),realPolesIndexInA(index)) = real(poles(realPolesIndexInPoles(index)));
        % end
        % 
        % for row = 1:length(realPolesIndexInA)
        %     for col = 1:size(H,2)
        %         H(realPolesIndexInA(row),col) = H(realPolesIndexInA(row),col) - deltaC(col)/deltaD;
        %     end
        % end
        % 
        % 
        % for index1 = 1:length(complexPolesRealIndexInA)
        %     for index2 = 1:length(complexPolesRealIndexInA)
        %         H(complexPolesRealIndexInA(index1),complexPolesRealIndexInA(index2)) = real(poles(complexPolesIndexInPoles(index2)));
        %     end
        %     for index2 = 1:length(complexPolesImagIndexInA)
        %         H(complexPolesRealIndexInA(index1),complexPolesImagIndexInA(index2)) = imag(poles(complexPolesIndexInPoles(index2)));
        %     end
        % end
        % for index1 = 1:length(complexPolesImagIndexInA)
        %     for index2 = 1:length(complexPolesRealIndexInA)
        %         H(complexPolesImagIndexInA(index1),complexPolesRealIndexInA(index2)) = -1*imag(poles(complexPolesIndexInPoles(index2)));
        %     end
        %     for index2 = 1:length(complexPolesImagIndexInA)
        %         H(complexPolesImagIndexInA(index1),complexPolesImagIndexInA(index2)) = real(poles(complexPolesIndexInPoles(index2)));
        %     end
        % end
        % 
        % for row = 1:length(complexPolesRealIndexInA)
        %     for col = 1:size(H,2)
        %         H(complexPolesRealIndexInA(row),col) = H(complexPolesRealIndexInA(row),col) - deltaC(col)/deltaD;
        %         H(complexPolesImagIndexInA(row),col) = H(complexPolesImagIndexInA(row),col) - deltaC(col)/deltaD;
        %     end
        % end



        

        condH = cond(H);
        disp(["2: ", condH]);

        % [U, S, V] = svd(H);
        % 
        % 
        % threshold = 1e-2 * max(diag(S));
        % k = sum(diag(S) > threshold);
        % 
        % U_k = U;
        % S_k = S;
        % for index = k+1:size(S, 1)
        %     S_k(index, index) = 0;
        % end
        % V_k = V;
        % H = U_k * S_k * V_k';
        % 
        HTemp = balance(H);
        H = HTemp;
        condH = cond(H);
        disp(["2: ", condH]);


        eigenValues = eig(H);


        if isEnforcePolesStable
            poles = complex(-abs(real(eigenValues)), imag(eigenValues));
        else
            poles = eigenValues;
        end
        
        % poles = poles(2:end);
        % poles = poles(1:length(poles)-1);

        % nonzero_indices = abs(poles) > 1e-10;  % 模不为0的元素
        % poles = poles(nonzero_indices);

        normPoles = norm(abs(poles(:)));


        poles = sort(poles,'descend');


        % 使用unique函数处理共轭对
        poles = poles(:);

        % 创建一个包含原复数和其共轭的矩阵
        pairs = [real(poles), abs(imag(poles))];  % 注意：这里取虚部的绝对值

        % 使用unique函数去除重复（基于实部和虚部的绝对值）
        [~, idx] = unique(pairs, 'rows', 'stable');

        % 注意：这种方法会保留虚部为正或为零的元素
        % 如果你想要其他策略（如保留第一个出现的），需要调整
        poles = poles(idx);

        % if length(poles) > realPolesNum + complexPolesnum
        %     poles  = poles(1:realPolesNum + complexPolesnum);
        % end
        % 
        % polesTemp = poles;
        % poles = [];
        % for indexPoles = 1:length(polesTemp)
        %     if real(polesTemp(indexPoles)) < fmax/frequencyAverage && imag(polesTemp(indexPoles)) < fmax/frequencyAverage
        %         poles = [poles, polesTemp(indexPoles)]
        %     end
        % end

        poles = reshape(poles,1,length(poles));
    end
    

    realPolesIndexInPoles = find(abs(imag(poles)) <= tolImagEqualZero);
    complexPolesIndexInPoles = find(abs(imag(poles)) > tolImagEqualZero);

    AColNum = length(realPolesIndexInPoles) + 2*length(complexPolesIndexInPoles);
    if isProportional
        AColNum = AColNum + 1;
        proportionalIndexInA = AColNum;
    end
    if isConstant
        AColNum = AColNum + 1;
        constantIndexInA = AColNum;
    end

    

    realPolesIndexInA = 1:length(realPolesIndexInPoles);
    temp = 1:length(complexPolesIndexInPoles);
    complexPolesRealIndexInA = length(realPolesIndexInPoles) - 1 + 2 * temp;
    complexPolesImagIndexInA = complexPolesRealIndexInA + 1;

    A = zeros(frequencyNum, AColNum);


    realPolesCoefficient = zeros(frequencyNum,length(realPolesIndexInPoles));

    for freqIndex = 1:frequencyNum
        for index = 1:length(realPolesIndexInPoles)
            realPolesCoefficient(freqIndex,index) = 1 / (s(freqIndex) - poles(realPolesIndexInPoles(index)));
        end
    end

    complexPolesCoefficientReal = zeros(frequencyNum,length(complexPolesIndexInPoles));
    complexPolesCoefficientImag = zeros(frequencyNum,length(complexPolesIndexInPoles));

    for freqIndex = 1:frequencyNum
        for index = 1:length(complexPolesIndexInPoles)
            complexPolesCoefficientReal(freqIndex,index) = 1 / (s(freqIndex) - poles(complexPolesIndexInPoles(index))) + 1 / (s(freqIndex) - conj(poles(complexPolesIndexInPoles(index)))) ;
            complexPolesCoefficientImag(freqIndex,index) = 1j / (s(freqIndex) - poles(complexPolesIndexInPoles(index))) - 1j / (s(freqIndex) - conj(poles(complexPolesIndexInPoles(index)))) ;
        end
    end


    for freqIndex = 1:frequencyNum
        for coeffIndex = 1:length(realPolesIndexInA)
            A(freqIndex,realPolesIndexInA(coeffIndex)) = realPolesCoefficient(freqIndex,coeffIndex);
        end
        for coeffIndex = 1:length(complexPolesRealIndexInA)
            A(freqIndex,complexPolesRealIndexInA(coeffIndex)) = complexPolesCoefficientReal(freqIndex,coeffIndex);
        end
        for coeffIndex = 1:length(complexPolesImagIndexInA)
            A(freqIndex,complexPolesImagIndexInA(coeffIndex)) = complexPolesCoefficientImag(freqIndex,coeffIndex);
        end

        if isProportional
            A(freqIndex,proportionalIndexInA) = s(freqIndex);
        end
        if isConstant
            A(freqIndex,constantIndexInA) = 1;
        end
    end


    

    ARealImag = [real(A);imag(A)];
    b = [real(sparameterAllPort.');imag(sparameterAllPort.')];

    

    scaleColFactor = zeros(size(ARealImag, 2),size(ARealImag, 2));
    for col = 1:size(ARealImag, 2)
        scaleColFactor(col,col) = norm(ARealImag(:,col));
        ARealImag(:,col) = ARealImag(:,col)/scaleColFactor(col,col);
    end



    condARealImag = cond(ARealImag);
    disp(["3: ", condARealImag]);


    % [U, S, V] = svd(ARealImag);
    % 
    % 
    % threshold = 1e-2 * max(diag(S));
    % k = sum(diag(S) > threshold);
    % 
    % U_k = U(:, 1:k);
    % S_k = S(1:k, 1:k);
    % V_k = V(:, 1:k);
    % ARealImag = U_k * S_k * V_k';


    condARealImag = cond(ARealImag);
    disp(["3: ", condARealImag]);


    % for row = 1:size(ARealImag,1)
    %     ARealImag(row,:) = ARealImag(row,:) / sum(abs(ARealImag(row,:)));
    %     b(row) = b(row) /  sum(abs(ARealImag(row,:)));
    % end


    % x = linsolve(ARealImag,b);
    % x = ARealImag \ b;
    % x = pinv(ARealImag)* b;
    % x = lsqminnorm(ARealImag, b);
    % x = robustfit(ARealImag, b, 'huber', [], 'off');
    [m, n] = size(ARealImag);
    [p, q] = size(b);
    X_robust = zeros(n, q);   % 每列对应 B 的一列的解
    for i = 1:q
        X_robust(:, i) = robustfit(ARealImag, b(:, i), 'huber', [], 'off');
    end
    x = X_robust;

    x = scaleColFactor \ x;



    residue = zeros(numPorts*numPorts,length(realPolesIndexInPoles) + 2*length(complexPolesIndexInPoles));
    

    for indexPort = 1:numPorts*numPorts
        for indexRealPoles = 1:length(realPolesIndexInPoles)
            residue(indexPort,indexRealPoles) = x(realPolesIndexInA(indexRealPoles),indexPort);
        end
        for indexComplexPoles = 1:length(complexPolesIndexInPoles)
            residue(indexPort,indexComplexPoles) = x(complexPolesRealIndexInA(indexComplexPoles),indexPort) + 1j * x(complexPolesImagIndexInA(indexComplexPoles),indexPort);
        end
    end
    

    proportional = [];
    if isProportional
        proportional = x(proportionalIndexInA,:);
    end
    constant = [];
    if isConstant
        constant = x(constantIndexInA,:);
    end


    % polesTemp = [];
    % residueTemp = [];
    % proportionalTemp = [];
    % 
    % if isNormalFrequency
    %     polesTemp = poles * frequencyAverage;
    %     residueTemp = residue * frequencyAverage;
    %     proportionalTemp = proportional / frequencyAverage;
    % else
    %     polesTemp = poles;
    %     residueTemp = residue;
    %     proportionalTemp = proportional;
    % end

    if isNormalFrequency
        poles = poles * frequencyAverage;
        residue = residue * frequencyAverage;
        proportional = proportional / frequencyAverage;
    end
    


    sparameterFit = getFittingData(numPorts,frequency,poles,residue,proportional,constant);

    rmse = getVectorFittingError(sparameter,sparameterFit);

    if isNormalFrequency
        poles = poles / frequencyAverage;
        residue = residue / frequencyAverage;
        proportional = proportional * frequencyAverage;
    end


    disp(['the poles of iteration is ',num2str(poles)]);

    disp(['the iteration num is ',num2str(currentIterationNum)]);
    disp(['VectorFiting rmse: ', num2str(rmse)]);

    if rmse < error
        break;
    end

    iterationNum = iterationNum - 1;
    currentIterationNum = currentIterationNum + 1;
end

if isNormalFrequency
    poles = poles * frequencyAverage;
    residue = residue * frequencyAverage;
    proportional = proportional / frequencyAverage;
end

vfError =rmse;

end