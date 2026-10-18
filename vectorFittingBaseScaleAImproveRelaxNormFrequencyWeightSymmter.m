function [poles,residue,proportional,constant, vfError] = vectorFittingBaseScaleAImproveRelaxNormFrequencyWeightSymmter(vectorFittingParameter)
%UNTITLED 此处显示有关此函数的摘要
%   此处显示详细说明

%set vectorfitting parameter.
numPorts = vectorFittingParameter.numPorts;
frequency = vectorFittingParameter.frequency;
sparameter = vectorFittingParameter.sparameter;
realPolesNum = vectorFittingParameter.realPolesNum;
complexPolesnum = vectorFittingParameter.complexPolesnum;
isProportional = vectorFittingParameter.isProportional;
isConstant = vectorFittingParameter.isConstant;
iterationNum = vectorFittingParameter.iterationNum;
error = vectorFittingParameter.fittingError;
isEnforcePolesStable = vectorFittingParameter.isEnforcePolesStable;


%define variable of often use.
frequencyNum = length(frequency);
fmin = frequency(1);
fmax = frequency(frequencyNum);
frequencyAverage = mean(frequency);
s = 1j*2*pi*frequency/frequencyAverage;
tolImagEqualZero = 1e-12;  % 设置容差判断是否小于0

%combine S parameter matrix.
sparameterAllPort = zeros(numPorts*(numPorts+1)/2, frequencyNum);
for i = 1:numPorts
    for j = i:numPorts
        sparameterAllPort((i-1)*numPorts+j,:) = sparameter(i,j,:);
    end
end


%weight of S parameter
weight = zeros(numPorts*(numPorts+1)/2, frequencyNum);
for dim1 = 1:numPorts
    for dim2 = dim1:numPorts
        for dim3 = 1:frequencyNum
            weight((dim1-1)*numPorts + dim2, dim3) = sqrt(norm(squeeze(sparameter(dim1,dim2,:))));
            %%%vectorfitting precision can improve but model is error and can solve Z dc is not same.
            % weight((dim1-1)*numPorts + dim2, dim3) = weight((dim1-1)*numPorts + dim2, dim3) * sqrt(frequency(dim3));
        end
    end
end


%generate init poles.
realPoles = -2*pi*linspace(fmin,fmax,realPolesNum);
belta = 2*pi*linspace(fmin,fmax,complexPolesnum);
% [maxComplexPolesNum,maxComplexPolesReference] = computeComplexPolesNum(frequency,sparameter, 1e-2);
% belta = maxComplexPolesReference(1:complexPolesnum);
% realPoles = 2*pi*logspace(log(fmin),log(fmax),realPolesNum);
% belta = 2*pi*logspace(log(fmin),log(fmax),complexPolesnum);
complexPoles = -abs(vectorFittingParameter.complexPolesRealCoefficient)*belta + belta*1j;
poles = [realPoles,complexPoles]/frequencyAverage;


disp(['the init poles is ',num2str(poles)]);
disp(['the init poles num is ',num2str(length(poles))]);


currentIterationNum = 1;

while iterationNum

    realPolesIndexInPoles = find(abs(imag(poles)) <= tolImagEqualZero);
    complexPolesIndexInPoles = find(abs(imag(poles)) > tolImagEqualZero);

    AColNum = length(realPolesIndexInPoles) + 2*length(complexPolesIndexInPoles);
    ADeltaColNum = AColNum + 1;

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

    A = zeros(numPorts*(numPorts+1)/2, frequencyNum, AColNum + ADeltaColNum);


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





    for portIndex = 1:numPorts*(numPorts+1)/2
        for freqIndex = 1:frequencyNum
            for coeffIndex = 1:length(realPolesIndexInA)
                A(portIndex,freqIndex,realPolesIndexInA(coeffIndex)) = weight(portIndex, freqIndex) * realPolesCoefficient(freqIndex,coeffIndex);
            end
            for coeffIndex = 1:length(complexPolesRealIndexInA)
                A(portIndex,freqIndex,complexPolesRealIndexInA(coeffIndex)) = weight(portIndex, freqIndex) * complexPolesCoefficientReal(freqIndex,coeffIndex);
            end
            for coeffIndex = 1:length(complexPolesImagIndexInA)
                A(portIndex,freqIndex,complexPolesImagIndexInA(coeffIndex)) = weight(portIndex, freqIndex) * complexPolesCoefficientImag(freqIndex,coeffIndex);
            end

            if isProportional
                A(portIndex,freqIndex,proportionalIndexInA) = weight(portIndex, freqIndex) * s(freqIndex);
            end
            if isConstant
                A(portIndex,freqIndex,constantIndexInA) = weight(portIndex, freqIndex) * 1;
            end



            for coeffIndex = 1:length(realPolesIndexInA)
                A(portIndex,freqIndex,AColNum + realPolesIndexInA(coeffIndex)) = -1*weight(portIndex, freqIndex) * sparameterAllPort(portIndex,freqIndex)*realPolesCoefficient(freqIndex,coeffIndex);
            end
            for coeffIndex = 1:length(complexPolesRealIndexInA)
                A(portIndex,freqIndex,AColNum + complexPolesRealIndexInA(coeffIndex)) =  -1*weight(portIndex, freqIndex) * sparameterAllPort(portIndex,freqIndex)*complexPolesCoefficientReal(freqIndex,coeffIndex);
            end
            for coeffIndex = 1:length(complexPolesImagIndexInA)
                A(portIndex,freqIndex,AColNum + complexPolesImagIndexInA(coeffIndex)) =  -1*weight(portIndex, freqIndex) * sparameterAllPort(portIndex,freqIndex)*complexPolesCoefficientImag(freqIndex,coeffIndex);
            end
            A(portIndex,freqIndex,end) = -1 * weight(portIndex, freqIndex) * sparameterAllPort(portIndex,freqIndex);

        end
    end








    ACombine = reshape(A,size(A,1) * size(A,2),size(A,3));
    ARealImag = [real(ACombine);imag(ACombine)];
    ARealImagRelax = [ARealImag;zeros(2,size(ARealImag,2))];
    ARealImagRelax(end-1,AColNum+realPolesIndexInA) = real(sum(realPolesCoefficient,1));
    ARealImagRelax(end-1,AColNum+complexPolesRealIndexInA) = real(sum(complexPolesCoefficientReal,1));
    ARealImagRelax(end-1,AColNum+complexPolesImagIndexInA) = real(sum(complexPolesCoefficientImag,1));
    ARealImagRelax(end,AColNum+realPolesIndexInA) = imag(sum(realPolesCoefficient,1));
    ARealImagRelax(end,AColNum+complexPolesRealIndexInA) = imag(sum(complexPolesCoefficientReal,1));
    ARealImagRelax(end,AColNum+complexPolesImagIndexInA) = imag(sum(complexPolesCoefficientImag,1));
    

    bRelax = zeros(size(ARealImagRelax,1),1);
    weightRelax = norm(weight.*sparameterAllPort)/frequencyNum;
    bRelax(end-1) = (weightRelax) * frequencyNum * numPorts*(numPorts+1)/2;
    bRelax(end) = 0;

    scale = [];
    for index = 1:size(ARealImagRelax,2)
        scale(index)=norm(ARealImagRelax(:,index),2); %Euclidian norm
        ARealImagRelax(:,index)=ARealImagRelax(:,index)./scale(index);
    end




    % x = linsolve(ARealImag,bRealImag);
    x = ARealImagRelax\bRelax;
    % x = pinv(ARealImag)*bRealImag;
    % x = lsqminnorm(ARealImag, bRealImag);
    % x = robustfit(ARealImag, bRealImag, 'huber', [], 'off');
    % x = lsqr(ARealImag, bRealImag);

    x=x./scale.';



    if any(isnan(x), 'all')
        break;
    end



    deltaC = x(AColNum + 1:end-1);
    deltaD = x(end);


    AH = zeros(length(deltaC),length(deltaC));
    bH = zeros(length(deltaC),1);

    for index = 1:length(realPolesIndexInA)
        AH(realPolesIndexInA(index),realPolesIndexInA(index)) = real(poles(realPolesIndexInPoles(index)));
        bH(realPolesIndexInA(index)) = 1;
    end


    for index = 1:length(complexPolesIndexInPoles)
        AH(complexPolesRealIndexInA(index),complexPolesRealIndexInA(index)) = real(poles(complexPolesIndexInPoles(index)));
        AH(complexPolesRealIndexInA(index),complexPolesImagIndexInA(index)) = imag(poles(complexPolesIndexInPoles(index)));
        AH(complexPolesImagIndexInA(index),complexPolesRealIndexInA(index)) = -imag(poles(complexPolesIndexInPoles(index)));
        AH(complexPolesImagIndexInA(index),complexPolesImagIndexInA(index)) = real(poles(complexPolesIndexInPoles(index)));
    end


    for index1 = 1:length(complexPolesRealIndexInA)
        bH(complexPolesRealIndexInA(index1)) = 2;
    end

    for index2 = 1:length(complexPolesImagIndexInA)
        bH(complexPolesImagIndexInA(index2)) = 0;
    end
    H = AH-bH * transpose(deltaC/deltaD);

    eigenValues = eig(H);


    if isEnforcePolesStable
        poles = complex(-abs(real(eigenValues)), imag(eigenValues));
    else
        poles = eigenValues;
    end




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
    poles = nonzeros(poles);
    poles = reshape(poles,1,length(poles));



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

    scale = [];
    for index = 1:size(ARealImag,2)
        scale(index)=norm(ARealImag(:,index),2); %Euclidian norm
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

    x=x./scale.';

    



    residue = zeros(numPorts*numPorts,length(realPolesIndexInPoles) + length(complexPolesIndexInPoles));


    for indexPort = 1:numPorts*numPorts
        for indexRealPoles = 1:length(realPolesIndexInPoles)
            residue(indexPort,realPolesIndexInPoles(indexRealPoles)) = x(realPolesIndexInA(indexRealPoles),indexPort);
        end
        for indexComplexPoles = 1:length(complexPolesIndexInPoles)
            residue(indexPort,complexPolesIndexInPoles(indexComplexPoles)) = x(complexPolesRealIndexInA(indexComplexPoles),indexPort) + 1j * x(complexPolesImagIndexInA(indexComplexPoles),indexPort);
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


    for index1 = 1:numPorts
        for index2 = index1:numPorts
            residue((index2-1)*numPorts+index1,:) = residue((index1-1)*numPorts+index2,:);
            constant((index2-1)*numPorts+index1) = constant((index1-1)*numPorts+index2);
        end
    end



    poles = poles * frequencyAverage;
    residue = residue * frequencyAverage;
    proportional = proportional / frequencyAverage;

    sparameterFit = getFittingData(numPorts,frequency,poles,residue,proportional,constant);

    rmse = getVectorFittingError(sparameter,sparameterFit);

    


    disp(['the poles of iteration is ',num2str(poles)]);
    disp(['the poles num is ',num2str(length(poles))]);
    disp(['the iteration num is ',num2str(currentIterationNum)]);
    disp(['VectorFiting rmse: ', num2str(rmse)]);

    poles = poles / frequencyAverage;
    residue = residue / frequencyAverage;
    proportional = proportional * frequencyAverage;

    if rmse < error
        break;
    end

    iterationNum = iterationNum - 1;
    currentIterationNum = currentIterationNum + 1;
end

vfError =rmse;

poles = poles * frequencyAverage;
residue = residue * frequencyAverage;
proportional = proportional / frequencyAverage;

end