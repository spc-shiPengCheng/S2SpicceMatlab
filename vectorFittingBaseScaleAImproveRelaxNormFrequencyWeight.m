function [poles,residue,proportional,constant, vfError] = vectorFittingBaseScaleAImproveRelaxNormFrequencyWeight(vectorFittingParameter)
%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: Vector Fitting function.
%%% Input parameters:
%%%     vectorFittingParameter  ----    The fitting parameter struct.
%%% Output parameters:
%%%     poles                   ----    The pole of fitting.
%%%     residue                 ----   The residue of fitting.
%%%     proportional            ----    The proportional of fitting.
%%%     constant                ----    The constant of fitting.
%%%     vfError                 ----    The error of fitting.
%%%%%%%%%%%%%%%%%%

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
sparameterAllPort = zeros(numPorts*numPorts, frequencyNum);
for i = 1:numPorts
    for j = 1:numPorts
        sparameterAllPort((i-1)*numPorts+j,:) = sparameter(i,j,:);
    end
end


%weight of S parameter
weight = zeros(numPorts*numPorts, frequencyNum);
for dim1 = 1:numPorts
    for dim2 = 1:numPorts
        for dim3 = 1:frequencyNum
            % weight((dim1-1)*numPorts + dim2, dim3) = (norm(squeeze(sparameter(dim1,dim2,:))));
            % weight((dim1-1)*numPorts + dim2, dim3) = 1;
            weight((dim1-1)*numPorts + dim2, dim3) = 1/abs(sparameter(dim1,dim2,dim3)+1e-12);
            %%%vectorfitting precision can improve but model is error and can solve Z dc is not same.
            % weight((dim1-1)*numPorts + dim2, dim3) = weight((dim1-1)*numPorts + dim2, dim3) * (frequency(dim3));
        end
    end
end


%generate init poles.
if fmin == 0
    realPoles = -2*pi*linspace(1,fmax,realPolesNum);
    belta = 2*pi*linspace(1,fmax,complexPolesnum);
else
    realPoles = -2*pi*linspace(fmin,fmax,realPolesNum);
    belta = 2*pi*linspace(fmin,fmax,complexPolesnum);
end

% [maxComplexPolesNum,maxComplexPolesReference] = computeComplexPolesNum(frequency,sparameter, 1e-2);
% belta = 2*pi*frequency(maxComplexPolesReference(1:complexPolesnum))';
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






    % A_ri = np.hstack((A.real, A.imag))

    % # calculation of matrix sizes after QR decomposition:
    % # stacked coefficient matrix (A.real, A.imag) has shape (L, M, N)
    % # with
    % # L = n_responses = n_ports ** 2
    % # M = 2 * n_freqs (because of hstack with 2x n_freqs)
    % # N = n_cols_unused + n_cols_used
    % # then
    % # R has shape (L, K, N) with K = min(M, N)
    dim_m = 2 * frequencyNum;
    dim_n = AColNum + ADeltaColNum;
    dim_k = min(dim_m, dim_n);

    % # QR decomposition
    % # R = np.linalg.qr(A_ri, 'r')

    % # direct QR of stacked matrices for linalg.qr() only works with numpy>=1.22.0
    % # workaround for old numpy:
    R = zeros(numPorts*numPorts, dim_k, dim_n);


    % ATemp = [real(A);imag(A)];
    ATemp = cat(2, real(A), imag(A));   % 沿第2维（列）拼接
    for index = 1:numPorts*numPorts
        [Q,r1] = qr(squeeze(ATemp(index,:,:)),0);
        R(index,:,:) = r1;
    end

    % # only R22 is required to solve for c_res and d_res
    % # R12 and R22 can have a different number of rows, depending on K
    if (dim_k == dim_m)
        % # K = M
        n_rows_r12 = frequencyNum;
        n_rows_r22 = frequencyNum;
    else
        % # K = N
        n_rows_r12 = AColNum;
        n_rows_r22 = ADeltaColNum;
    end
    R22 = R(:, n_rows_r12+1:end, AColNum+1:end);

    % # weighting
    % R22 = weights_responses[:, None, None] * R22

    % # assemble compressed coefficient matrix A_fast by row-stacking individual upper triangular matrices R22
    dim0 = numPorts*numPorts * n_rows_r22 + 1;

    A_fast = zeros(dim0, ADeltaColNum);
    A_fast(1:end-1, :) = reshape(R22,[dim0 - 1, ADeltaColNum]);






    % ACombine = reshape(A,size(A,1) * size(A,2),size(A,3));
    % ARealImag = [real(ACombine);imag(ACombine)];

    ARealImag = A_fast;

    %
    % ARealImagRelax = [ARealImag;zeros(1,size(ARealImag,2))];
    % ARealImagRelax(end,AColNum+realPolesIndexInA) = real(sum(realPolesCoefficient,1));
    % ARealImagRelax(end,AColNum+complexPolesRealIndexInA) = real(sum(complexPolesCoefficientReal,1));
    % ARealImagRelax(end,AColNum+complexPolesImagIndexInA) = real(sum(complexPolesCoefficientImag,1));
    % ARealImagRelax(end,end) = 1;
    %
    %
    % bRelax = zeros(size(ARealImagRelax,1),1);
    % weightRelax = norm(weight.*sparameterAllPort)/frequencyNum;
    % bRelax(end) = weightRelax*frequencyNum *numPorts*numPorts;
    %
    % ARealImagRelax(end,:) = weightRelax*ARealImagRelax(end,:);




    ARealImagRelax = [ARealImag;zeros(2,size(ARealImag,2))];
    ARealImagRelax(end-1,realPolesIndexInA) = real(sum(realPolesCoefficient,1));
    ARealImagRelax(end-1,complexPolesRealIndexInA) = real(sum(complexPolesCoefficientReal,1));
    ARealImagRelax(end-1,complexPolesImagIndexInA) = real(sum(complexPolesCoefficientImag,1));
    ARealImagRelax(end-1,end) = 1;
    ARealImagRelax(end,realPolesIndexInA) = imag(sum(realPolesCoefficient,1));
    ARealImagRelax(end,complexPolesRealIndexInA) = imag(sum(complexPolesCoefficientReal,1));
    ARealImagRelax(end,complexPolesImagIndexInA) = imag(sum(complexPolesCoefficientImag,1));
    ARealImagRelax(end,end) = 1;


    bRelax = zeros(size(ARealImagRelax,1),1);
    weightRelax = norm(weight.*sparameterAllPort)/frequencyNum;
    % bRelax(end-1) = frequencyNum ;
    bRelax(end) = 0;


    bRelax(end-1) = weightRelax*frequencyNum*weightRelax*weightRelax*weightRelax;
    ARealImagRelax(end-1,:) = weightRelax*ARealImagRelax(end-1,:);
    ARealImagRelax(end,:) = weightRelax*ARealImagRelax(end,:);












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



    deltaC = x(1:end-1);
    deltaD = x(end);
    if abs(deltaD) < 1e-8
        deltaD = deltaD/abs(deltaD)*1e-8;
    end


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
    if isempty(poles)
        break;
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




    indexSave = [];
    for index = 2:length(poles)
        if abs(imag(poles(index))) <= tolImagEqualZero
            if abs(real(poles(index))) > 2*pi*frequency(end)/frequencyAverage*10 ...
                    || abs(real(poles(index))) < 2*pi*frequency(1)/frequencyAverage*0.1

            else
                indexSave = [indexSave,index];
            end
        else
            if abs(imag(poles(index))) > 2*pi*frequency(end)/frequencyAverage*10 ...
                    || abs(real(poles(index))) > 2*pi*frequency(end)/frequencyAverage*vectorFittingParameter.complexPolesRealCoefficient*10 ...
                    || abs(imag(poles(index))) < 2*pi*frequency(1)/frequencyAverage*0.01...
                    ||abs(real(poles(index))) < 2*pi*frequency(1)/frequencyAverage*vectorFittingParameter.complexPolesRealCoefficient*0.01...
                    % || abs(abs(imag(poles(index))) - abs(imag(poles(index-1)))) < 2*pi*2e7/frequencyAverage

            else
                indexSave = [indexSave,index];
            end
        end
    end

    poles = poles(indexSave);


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