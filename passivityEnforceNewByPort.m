function [residueRes,constantRes] = passivityEnforceNewByPort(numPorts,frequency, ...
    poles,residue,proportional,constant,isProportional,isConstant,iterations)
%UNTITLED 此处显示有关此函数的摘要
%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: passivity enforce model by port.
%%% Input parameters:
%%%     numPorts            ----    Port num of scattering parameters.
%%%     frequency           ----    Frequency to be calculated.
%%%     poles               ----    The poles of matrix.
%%%     residue             ----    The residue of matrix.
%%%     proportional        ----    The proportional of matrix.
%%%     constant            ----    The constant of matrix.
%%%     isProportional      ----    Whether is proportional.
%%%     isConstant          ----    Whether is constant .
%%%     iterations          ----    The iterations of passive enforce.
%%% Output parameters:
%%%     residueRes          ----    The residueRes matrix of passive enforce.
%%%     constantRes         ----    The constantRes matrix of passive enforce.
%%%%%%%%%%%%%%%%%%


tolImagEqualZero = 1e-10;  % 设置容差判断是否小于0
frequencyNum = length(frequency);
s = 1j*2*pi*frequency;


v = round( linspace(1, length(frequency), 10) );
frequencyVioIndex = [];
residueOrigin = residue;
proportionalOrigin = proportional;
constantOrigin = constant;


delta = 0.99999;
currentIterationNum = 1;
while iterations >= 0


    sParameterFit = getFittingDataByPort(numPorts,frequency,poles,residue,proportional,constant);
    
    

    for index = 1:size(sParameterFit,3)
        [U,S,V] = svd(sParameterFit(:,:,index),"econ");
        if max(max(S)) > delta
            diagS = diag(S);
            indexMoreDelta = find(diagS > delta);
            tempS = zeros(numPorts,1);
            tempS(indexMoreDelta) = diagS(indexMoreDelta) - delta;
            newS = diag(tempS);
            sParameterFit(:,:,index) = U * newS * V';
            frequencyVioIndex = [frequencyVioIndex, index];
        else
            sParameterFit(:,:,index) = zeros(numPorts, numPorts);
        end
    end

    frequencyVioIndex = unique(frequencyVioIndex);


    sParameterFit = getFittingDataByPort(numPorts,frequency(frequencyVioIndex),poles,residue,proportional,constant);
    s = 1j*2*pi*frequency(frequencyVioIndex);
    frequencyNum = length(frequencyVioIndex);

    for index = 1:size(sParameterFit,3)
        [U,S,V] = svd(sParameterFit(:,:,index),"econ");
        if max(max(S)) > delta
            diagS = diag(S);
            indexMoreDelta = find(diagS > delta);
            tempS = zeros(numPorts,1);
            tempS(indexMoreDelta) = diagS(indexMoreDelta) - delta;
            newS = diag(tempS);
            sParameterFit(:,:,index) = U * newS * V';
        else
            sParameterFit(:,:,index) = zeros(numPorts, numPorts);
        end
    end


    AAll = [];
    realPolesIndexInPolesAll = {};
    complexPolesIndexInPolesAll = {};
    realPolesIndexInAAll = {};
    complexPolesImagIndexInAAll = {};
    for i = 1:numPorts
        for j = 1:numPorts
            realPolesIndexInPoles = find(abs(imag(poles{(i - 1)*numPorts + j})) <= tolImagEqualZero);
            realPolesIndexInPolesAll{end+1} = realPolesIndexInPoles;
            complexPolesIndexInPoles = find(abs(imag(poles{(i - 1)*numPorts + j})) > tolImagEqualZero);
            complexPolesIndexInPolesAll{end+1} = complexPolesIndexInPoles;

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
            realPolesIndexInAAll{end+1} = realPolesIndexInA;
            temp = 1:length(complexPolesIndexInPoles);
            complexPolesRealIndexInA = length(realPolesIndexInPoles) - 1 + 2 * temp;
            complexPolesImagIndexInA = complexPolesRealIndexInA + 1;
            complexPolesImagIndexInAAll{end+1} = complexPolesImagIndexInA;

            A = zeros(frequencyNum, AColNum);


            realPolesCoefficient = zeros(frequencyNum,length(realPolesIndexInPoles));

            for freqIndex = 1:frequencyNum
                for index = 1:length(realPolesIndexInPoles)
                    realPolesCoefficient(freqIndex,index) = 1 / (s(freqIndex) - poles{(i - 1)*numPorts + j}(realPolesIndexInPoles(index)));
                end
            end

            complexPolesCoefficientReal = zeros(frequencyNum,length(complexPolesIndexInPoles));
            complexPolesCoefficientImag = zeros(frequencyNum,length(complexPolesIndexInPoles));

            for freqIndex = 1:frequencyNum
                for index = 1:length(complexPolesIndexInPoles)
                    complexPolesCoefficientReal(freqIndex,index) = 1 / (s(freqIndex) - poles{(i - 1)*numPorts + j}(complexPolesIndexInPoles(index))) + 1 / (s(freqIndex) - conj(poles{(i - 1)*numPorts + j}(complexPolesIndexInPoles(index)))) ;
                    complexPolesCoefficientImag(freqIndex,index) = 1j / (s(freqIndex) - poles{(i - 1)*numPorts + j}(complexPolesIndexInPoles(index))) - 1j / (s(freqIndex) - conj(poles{(i - 1)*numPorts + j}(complexPolesIndexInPoles(index)))) ;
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


            AAll = [AAll,A];

        end
    end



    


    ARealImag = [real(AAll);imag(AAll)];
    sparameterAllPort = zeros(numPorts*numPorts, frequencyNum);
    for i = 1:numPorts
        for j = 1:numPorts
            sparameterAllPort((i-1)*numPorts+j,:) = sParameterFit(i,j,:);
        end
    end
    b = [real(sparameterAllPort.');imag(sparameterAllPort.')];

    scale = [];
    for index = 1:size(ARealImag,2)
        scale(index)=norm(ARealImag(:,index),2); %Euclidian norm
        if scale(index) == 0
            scale(index) = 1;
        end
        if isnan(scale(index))
            scale(index) = 1;
        end
        if isinf(scale(index))
            scale(index) = 1;
        end
        ARealImag(:,index)=ARealImag(:,index)./scale(index);
    end




    % x = linsolve(ARealImag,b);
    x = ARealImag \ b;
    % x = pinv(ARealImag)* b;
    % x = lsqminnorm(ARealImag, b);
    % x = robustfit(ARealImag, b, 'huber', [], 'off');
    % [m, n] = size(ARealImag);
    % [p, q] = size(b);
    % X_robust = zeros(n, q);   % 每列对应 B 的一列的解
    % for i = 1:q
    %     X_robust(:, i) = robustfit(ARealImag, b(:, i), 'huber', [], 'off');
    % end
    % x = X_robust;
    % x = lsqr(ARealImag,b);

    % 
    % x = [];
    % offset = 0;
    % for i = 1:numPorts
    %     for j = 1:numPorts
    %         AColNum = length(realPolesIndexInPolesAll{(i - 1)*numPorts + j}) + 2*length(complexPolesIndexInPolesAll{(i - 1)*numPorts + j});
    %         if isProportional
    %             AColNum = AColNum + 1;
    %             proportionalIndexInA = AColNum;
    %         end
    %         if isConstant
    %             AColNum = AColNum + 1;
    %             constantIndexInA = AColNum;
    %         end
    % 
    %         xTemp = ARealImag(:,offset+1:offset+AColNum) \ b;
    % 
    % 
    %         x = [x;xTemp];
    % 
    % 
    %         offset = AColNum;
    %     end
    % end


    x=x./scale.';



    for i = 1:numPorts
        for j = 1:numPorts

            residueNew = zeros(1,length(realPolesIndexInPolesAll{(i - 1)*numPorts + j}) + length(complexPolesIndexInPolesAll{(i - 1)*numPorts + j}));


            for indexPort = 1:numPorts*numPorts
                for indexRealPoles = 1:length(realPolesIndexInPolesAll{(i - 1)*numPorts + j})
                    residueNew(indexPort,realPolesIndexInPolesAll{(i - 1)*numPorts + j}(indexRealPoles)) = x(realPolesIndexInAAll{(i - 1)*numPorts + j}(indexRealPoles),indexPort);
                end
                for indexComplexPoles = 1:length(complexPolesIndexInPolesAll{(i - 1)*numPorts + j})
                    residueNew(indexPort,complexPolesIndexInPolesAll{(i - 1)*numPorts + j}(indexComplexPoles)) = x(complexPolesImagIndexInAAll{(i - 1)*numPorts + j}(indexComplexPoles),indexPort) + 1j * x(complexPolesImagIndexInAAll{(i - 1)*numPorts + j}(indexComplexPoles),indexPort);
                end
            end
            residue{(i - 1)*numPorts + j} = residue{(i - 1)*numPorts + j} - residueNew;

        end
    end
    

    


    
    if isProportional
        proportional = proportional - x(proportionalIndexInA,:);
    end

    if isConstant
        constant = constant - x(constantIndexInA,:);
    end

    

    sParameterFit = getFittingDataByPort(numPorts,frequency,poles,residue,proportional,constant);


    

    iterations = iterations - 1;
    currentIterationNum = currentIterationNum + 1;

    maxSigular = [];
    frequencyVioIndexTemp = [];
    for index = 1:size(sParameterFit,3)
        [U,S,V] = svd(sParameterFit(:,:,index),"econ");
        maxSigular = [maxSigular,max(S)];
        if max(max(S)) > delta
            frequencyVioIndexTemp = [frequencyVioIndexTemp, index];
        end
    end



    disp(['the passivivty of iteration is ',num2str(currentIterationNum)]);
    disp(['the x is ',num2str(max(maxSigular))]);

    if max(maxSigular) <= 1
        break;
    end

    if ~all(ismember(frequencyVioIndexTemp, frequencyVioIndex));
        frequencyVioIndex = [frequencyVioIndex, frequencyVioIndexTemp];
        residue = residueOrigin;
        proportional = proportionalOrigin;
        constant = constantOrigin;
    end

end


residueRes = residue;
constantRes = constant;

end