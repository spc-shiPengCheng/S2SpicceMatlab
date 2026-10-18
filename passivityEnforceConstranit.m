%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: passivity enforce with constraint.
%%% vector fitting.
%%%%%%%%%%%%%%%%%%
function [residueRes,constantRes] = passivityEnforceConstranit(numPorts,frequency, ...
    poles,residue,proportional,constant,isProportional,isConstant,iterations)
%UNTITLED 此处显示有关此函数的摘要
%   此处显示详细说明


tolImagEqualZero = 1e-10;  % 设置容差判断是否小于0
frequencyNum = length(frequency);
s = 1j*2*pi*frequency;

delta = 0.999;
currentIterationNum = 1;
while iterations >= 0


    sParameterFit = getFittingData(numPorts,frequency,poles,residue,proportional,constant);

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
    % x = ARealImag \ b;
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


    x = lstConstranit(ARealImag,b,residue);


    x=x./scale.';



    residueNew = zeros(numPorts*numPorts,length(realPolesIndexInPoles) + length(complexPolesIndexInPoles));


    for indexPort = 1:numPorts*numPorts
        for indexRealPoles = 1:length(realPolesIndexInPoles)
            residueNew(indexPort,realPolesIndexInPoles(indexRealPoles)) = x(realPolesIndexInA(indexRealPoles),indexPort);
        end
        for indexComplexPoles = 1:length(complexPolesIndexInPoles)
            residueNew(indexPort,complexPolesIndexInPoles(indexComplexPoles)) = x(complexPolesRealIndexInA(indexComplexPoles),indexPort) + 1j * x(complexPolesImagIndexInA(indexComplexPoles),indexPort);
        end
    end

    residue = residue - residueNew;


    
    if isProportional
        proportional = proportional - x(proportionalIndexInA,:);
    end

    if isConstant
        constant = constant - x(constantIndexInA,:);
    end

    

    sParameterFit = getFittingData(numPorts,frequency,poles,residue,proportional,constant);


    

    iterations = iterations - 1;
    currentIterationNum = currentIterationNum + 1;

    maxSigular = [];
    for index = 1:size(sParameterFit,3)
        [U,S,V] = svd(sParameterFit(:,:,index),"econ");
        maxSigular = [maxSigular,max(S)];
    end

    disp(['the passivivty of iteration is ',num2str(currentIterationNum)]);
    disp(['the x is ',num2str(max(maxSigular))]);

    if max(maxSigular) <= 1
        break;
    end

end


residueRes = residue;
constantRes = constant;

end



function [X_opt] = lstConstranit(A,B,C)

n =size(A,1);
m = size(A,2);

X_true = randn(m, m);

% --- 2. 定义 fmincon 所需参数 ---
% 目标函数: 最小化 ||A*X - B||_F^2
objFun = @(x) norm(A * reshape(x, size(X_true)) - B, 'fro')^2;

% 非线性约束函数
nonlcon = @(x) eigConstraint(x, A, C, size(X_true));

% 初始猜测值 (X0)，展开为一维向量
x0 = randn(numel(X_true), 1);

% 线性不等式约束 (A*x <= b)
Aineq = [];
bineq = [];
% 线性等式约束 (Aeq*x == beq)
Aeq = [];
beq = [];
% 变量上下界 (lb <= x <= ub)
lb = [];
ub = [];

% --- 3. 设置求解选项并求解 ---
options = optimoptions('fmincon', 'Display', 'iter', 'Algorithm', 'sqp');

% 求解
[x_opt, fval, exitflag, output] = fmincon(objFun, x0, Aineq, bineq, Aeq, beq, lb, ub, nonlcon, options);

% 将结果恢复为矩阵形式
X_opt = reshape(x_opt, size(X_true));

% % --- 4. 验证结果 ---
% disp('优化后的 X 矩阵:');
% disp(X_opt);
% disp(['最终目标函数值: ', num2str(fval)]);
% M_constrained = A * (X_opt + C);
% disp(['约束矩阵 A*(X+C) 的谱半径: ', num2str(max(abs(eig(M_constrained))))]);

end

% --- 辅助函数：非线性约束定义 ---
function [c, ceq] = eigConstraint(x, A, C, X_size)
    X = reshape(x, X_size);
    M = A * (X + C);
    eigenvalues = eig(M);
    c = abs(eigenvalues) - 1; % 谱半径约束：max(abs(eig)) <= 1
    ceq = [];                 % 无等式约束
end