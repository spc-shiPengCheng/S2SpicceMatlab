function [outputArg1,outputArg2] = vectorFitting(vectorFittingParameter)
%UNTITLED 此处显示有关此函数的摘要
%   此处显示详细说明

numPorts = vectorFittingParameter.numPorts;
frequency = vectorFittingParameter.frequency;
sparameter = vectorFittingParameter.sparameter;
realPolesNum = vectorFittingParameter.realPolesNum;
complexPolesnum = vectorFittingParameter.complexPolesnum;
isProportional = vectorFittingParameter.isProportional;
isConstant = vectorFittingParameter.isConstant;
frequencyNum = length(frequency);





sparameterAllPort = zeros(numPorts*numPorts, frequencyNum);

for i = 1:numPorts
    for j = 1:numPorts
        sparameterAllPort((i-1)*numPorts+j,:) = sparameter(i,j,:);
    end
end



fmin = frequency(1);
fmax = frequency(frequencyNum);
realPoles = linspace(fmin,fmax,realPolesNum);
complexPoles = linspace(fmin,fmax,complexPolesnum);
poles = [realPoles,complexPoles];

s = j*2*pi*frequency;


iterationNum = 100;
currentIterationNum = 1;
error = 1e-2;
while iterationNum


    tolImagEqualZero = 0;  % 设置容差判断是否小于0
    realPolesIndex = find(abs(imag(poles)) <= tolImagEqualZero);
    complexPolesIndex = find(abs(imag(poles)) > tolImagEqualZero);

    AColNum = length(realPolesIndex) + 2*length(complexPolesIndex);
    ADeltaColNum = AColNum ;
    if isProportional
        AColNum = AColNum + 1;
        proportionalIndexA = AColNum;
    end
    if isConstant
        AColNum = AColNum + 1;
        constantIndexA = AColNum;
    end

    

    realPolesIndexA = 1:length(realPolesIndex);
    temp = 1:length(complexPolesIndex);
    complexPolesRealIndexA = length(realPolesIndex) + temp;
    complexPolesImagIndexA = complexPolesRealIndexA + 1;

    A = zeros(numPorts*numPorts, frequencyNum, AColNum + ADeltaColNum);

    realPolesCoefficient = pinv(s - reshape(poles(realPolesIndex),[1,length(realPolesIndexA)]));
    complexPolesCoefficientReal = pinv(s - poles(complexPolesIndex)) + pinv(s - conj(poles(complexPolesIndex)));
    complexPolesCoefficientImag = j*pinv(s - poles(complexPolesIndex)) - j*pinv(s - conj(poles(complexPolesIndex)));

    for index = 1:numPorts*numPorts
        A(index,:,realPolesIndexA) = realPolesCoefficient';
        A(index,:,complexPolesRealIndexA) = complexPolesCoefficientReal';
        A(index,:,complexPolesImagIndexA) = complexPolesCoefficientImag';
        if isProportional
            A(index,:,proportionalIndexA) = s;
        end
        if isConstant
            A(index,:,constantIndexA) = 1;
        end
        

        A(index,:,AColNum + realPolesIndexA) = -1*reshape(repmat(sparameterAllPort(index,:),[1,1,frequencyNum]),frequencyNum,frequencyNum)*realPolesCoefficient';
        A(index,:,AColNum + complexPolesRealIndexA) = -1.*sparameterAllPort(index,:)*complexPolesCoefficientReal';
        A(index,:,AColNum + complexPolesImagIndexA) = -1.*sparameterAllPort(index,:)*complexPolesCoefficientImag';
        % A(index,:,end) = -1 * sparameterAllPort(index,:)';
    end
    

    

    % AReshape = reshape(A, [], size(A, 3));
    AReshape = reshape(A,numPorts*numPorts*frequencyNum, AColNum + ADeltaColNum);

    AReshapeRealImag = [real(AReshape);imag(AReshape)];

    % b = zeros(size(AReshapeRealImag,1),1);
    b = reshape(sparameterAllPort,size(sparameterAllPort,1) * size(sparameterAllPort,2),1);
    b = [real(b);imag(b)];
    x = linsolve(AReshapeRealImag,b);

    H = zeros(length(x),length(x));

    for index = 1:length(realPolesIndexA)
        H(realPolesIndexA(index),realPolesIndexA) = real(poles(realPolesIndex));
        H(realPolesIndexA(index),:) = H(realPolesIndexA(index),:) - x';
    end
    

    H(complexPolesRealIndexA,complexPolesRealIndexA) = real(poles(complexPolesIndex));
    H(complexPolesRealIndexA,complexPolesImagIndexA) = imag(poles(complexPolesIndex));
    H(complexPolesImagIndexA,complexPolesRealIndexA) = -1*imag(poles(complexPolesIndex));
    H(complexPolesImagIndexA,complexPolesImagIndexA) = real(poles(complexPolesIndex));
    H(complexPolesImagIndexA,:) = H(complexPolesImagIndexA,:) - x';

    eigenValues = eig(H);

    
    poles = complex(-abs(real(eigenValues)), imag(eigenValues));

    nonzero_indices = abs(poles) > tolImagEqualZero;  % 模不为0的元素
    poles = poles(nonzero_indices);



    poles = reshape(poles,1,length(poles));

    realPolesIndex = find(abs(imag(poles)) <= tolImagEqualZero);
    complexPolesIndex = find(abs(imag(poles)) > tolImagEqualZero);

    AColNum = length(realPolesIndex) + 2*length(complexPolesIndex);
    if isProportional
        AColNum = AColNum + 1;
        proportionalIndexA = AColNum;
    end
    if isConstant
        AColNum = AColNum + 1;
        constantIndexA = AColNum;
    end

    

    realPolesIndexA = 1:length(realPolesIndex);
    temp = 1:length(complexPolesIndex);
    complexPolesRealIndexA = length(realPolesIndex) + temp;
    complexPolesImagIndexA = complexPolesRealIndexA + 1;

    A = zeros(frequencyNum, AColNum);

    realPolesCoefficient = pinv(s - poles(realPolesIndex));
    complexPolesCoefficientReal = pinv(s - poles(complexPolesIndex)) + pinv(s - conj(poles(complexPolesIndex)));
    complexPolesCoefficientImag = j*pinv(s - poles(complexPolesIndex)) - j*pinv(s - conj(poles(complexPolesIndex)));

    
    A(:,realPolesIndexA) = realPolesCoefficient';
    A(:,complexPolesRealIndexA) = complexPolesCoefficientReal';
    A(:,complexPolesImagIndexA) = complexPolesCoefficientImag';
    if isProportional
        A(:,proportionalIndexA) = s(:);
    end
    if isConstant
        A(:,constantIndexA) = 1;
    end
   

    ARealImag = [real(A);imag(A)];
    b = [real(sparameterAllPort');imag(sparameterAllPort')];

    x = linsolve(ARealImag,b);

    residue = zeros(numPorts*numPorts,AColNum);
    

    for index = 1:numPorts*numPorts
        residue(index,realPolesIndex) = x(realPolesIndexA);
        residue(index,complexPolesIndex) = x(complexPolesRealIndexA) + j * x(complexPolesImagIndexA);
    end
    

    proportionalCoefficient = [];
    if isProportional
        proportionalCoefficient = x(proportionalIndexA,:);
    end
    constantCoefficient = [];
    if isConstant
        constantCoefficient = x(constantIndexA,:);
    end
    


    sparameterFit = getFittingData(numPorts,frequency,poles,residue,proportionalCoefficient,constantCoefficient);

    rmse = getVectorFittingError(sparameter,sparameterFit);

    

    disp(['the iteration num is ',num2str(currentIterationNum)]);
    disp(['VectorFiting rmse: ', num2str(rmse)]);

    if rmse < error
        break;
    end

    iterationNum = iterationNum - 1;
    currentIterationNum = currentIterationNum + 1;
end

end