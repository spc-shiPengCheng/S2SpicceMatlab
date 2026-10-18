function [poles,residue,proportional,constant, vfError] = vectorFittingBaseScaleANormFrequency(vectorFittingParameter)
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
tolImagEqualZero = 1e-10;  % 设置容差判断是否小于0
frequencyAverage = mean(frequency);
s = 1j*2*pi*frequency/frequencyAverage;

%combine S parameter matrix.
sparameterAllPort = zeros(numPorts*numPorts, frequencyNum);
for i = 1:numPorts
    for j = 1:numPorts
        sparameterAllPort((i-1)*numPorts+j,:) = sparameter(i,j,:);
    end
end


%generate init poles.
realPoles = 2*pi*linspace(fmin,fmax,realPolesNum);
belta = 2*pi*linspace(fmin,fmax,complexPolesnum);
complexPoles = 1e-2*belta + belta*1j;
poles = [realPoles,complexPoles]/frequencyAverage;


disp(['the init poles is ',num2str(poles)]);
disp(['the init poles num is ',num2str(length(poles))]);


currentIterationNum = 1;

while iterationNum

    realPolesIndexInPoles = find(abs(imag(poles)) <= tolImagEqualZero);
    complexPolesIndexInPoles = find(abs(imag(poles)) > tolImagEqualZero);

    AColNum = length(realPolesIndexInPoles) + 2*length(complexPolesIndexInPoles);
    ADeltaColNum = AColNum;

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

        end
    end







    ACombine = reshape(A,size(A,1) * size(A,2),size(A,3));
    ARealImag = [real(ACombine);imag(ACombine)];

    bCombine = reshape(sparameterAllPort,size(sparameterAllPort,1) * size(sparameterAllPort,2),1);
    bRealImag = [real(bCombine);imag(bCombine)];

    scale = [];
    for index = 1:size(ARealImag,2)
        scale(index)=norm(ARealImag(:,index),2); %Euclidian norm
        if scale(index) == 0
            scale(index) = 1;
        end
        ARealImag(:,index)=ARealImag(:,index)./scale(index);
    end




    % x = linsolve(ARealImag,bRealImag);
    x = ARealImag\bRealImag;
    % x = pinv(ARealImag)*bRealImag;
    % x = lsqminnorm(ARealImag, bRealImag);
    % x = robustfit(ARealImag, bRealImag, 'huber', [], 'off');
    % x = lsqr(ARealImag, bRealImag);

    x=x./scale.';





    deltaC = x(AColNum + 1:end);
    deltaD = 1;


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


    % HTemp = balance(H);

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
    % poles = nonzeros(poles);;
    nonzero_idx = ~(abs(real(poles)) < tolImagEqualZero & abs(imag(poles)) < tolImagEqualZero);
    poles_filtered = poles(nonzero_idx);
    poles = reshape(poles_filtered,1,length(poles_filtered));

    polesNewDeal = [];
    for index = 1:length(poles)
        if abs(real(poles(index))) < tolImagEqualZero
            isDelate = false;
            for indexfreqs = 1:length(s)
                if abs(imag(s(indexfreqs)) - imag(poles(index))) < tolImagEqualZero
                    isDelate = true;
                    break;
                end
            end

            if ~isDelate
                polesNewDeal = [polesNewDeal, poles(index)];
            end

            % if isDelate
            %     polesNewDeal = [polesNewDeal, -abs(imag(poles(index)))*1e-2 + poles(index)];
            % end
        else
            polesNewDeal = [polesNewDeal, poles(index)];
        end
    end

    poles = reshape(polesNewDeal,1,length(polesNewDeal));

    polesNewDeal = [];
    for index = 1:length(poles)
        if abs(poles(index)) > 1e-2
            polesNewDeal = [polesNewDeal, poles(index)];
        end
    end

    poles = reshape(polesNewDeal,1,length(polesNewDeal));

    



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

    if isnan(rmse)
        rmse = 1;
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