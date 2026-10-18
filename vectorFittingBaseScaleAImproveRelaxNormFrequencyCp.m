function [poles,residue,proportional,constant, vfError] = vectorFittingBaseScaleAImproveRelaxNormFrequencyCp(vectorFittingParameter)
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
frequencyAverage = 1;
s = 1j*2*pi*frequency/frequencyAverage;
tolImagEqualZero = 1e-10;  % 设置容差判断是否小于0

%combine S parameter matrix.
sparameterAllPort = zeros(numPorts*numPorts, frequencyNum);
for i = 1:numPorts
    for j = 1:numPorts
        sparameterAllPort((i-1)*numPorts+j,:) = sparameter(i,j,:);
    end
end



poles = [];
limit =-5e-5;


% for dim1 = 1:numPorts
%     for dim2 = 1:numPorts
%         % [peaks, peaksIndex] = findpeaks(squeeze(real(sparameter(i,j,:))));
%         % for index = 1:length(peaks)
%         %     poles = [poles,peaks(index)*1e7 + 1j*2*pi*frequency(peaksIndex(index))];
%         % end
%         % [peaks, peaksIndex] = findpeaks(squeeze(imag(sparameter(i,j,:))));
%         % for index = 1:length(peaks)
%         %     poles = [poles,peaks(index)*1e7 + 1j*2*pi*frequency(peaksIndex(index))];
%         % end
%         % [peaks, peaksIndex] = findpeaks(squeeze(-real(sparameter(i,j,:))));
%         % for index = 1:length(peaks)
%         %     poles = [poles,peaks(index)*1e7 + 1j*2*pi*frequency(peaksIndex(index))];
%         % end
%         % [peaks, peaksIndex] = findpeaks(squeeze(-imag(sparameter(i,j,:))));
%         % for index = 1:length(peaks)
%         %     poles = [poles,peaks(index)*1e7 + 1j*2*pi*frequency(peaksIndex(index))];
%         % end
% 
%         for freq = 2:frequencyNum-1
%             if (((limit< (real(sparameter(i,j,freq)) - real(sparameter(i,j,freq-1))) * (real(sparameter(i,j,freq)) - real(sparameter(i,j,freq+1)))) && ((real(sparameter(i,j,freq)) - real(sparameter(i,j,freq-1))) * (real(sparameter(i,j,freq)) - real(sparameter(i,j,freq+1))) < 0))) %&& abs(sparameter(i,j,freq)) > 1e-2
%                 poles = [poles,real(sparameter(i,j,freq))+1j*2*pi*frequency(freq)];
%             end
%             if  (limit<(imag(sparameter(i,j,freq)) - imag(sparameter(i,j,freq-1))) * (imag(sparameter(i,j,freq)) - imag(sparameter(i,j,freq+1)))) && (imag(sparameter(i,j,freq)) - imag(sparameter(i,j,freq-1))) * (imag(sparameter(i,j,freq)) - imag(sparameter(i,j,freq+1))) < 0 %&& abs(sparameter(i,j,freq)) > 1e-2
%                 poles = [poles,imag((sparameter(i,j,freq)))+1j*2*pi*frequency(freq)];
%             end
%         end
% 
%     end
% end



[maxComplexPolesNum,maxComplexPolesReference] = computeComplexPolesNum(frequency,sparameter, 9e-1, 9e-1);

poles = maxComplexPolesReference;


tol = 1e-10;  % 容差
% 方法：将复数视为二维点，使用 uniquetol 处理实部和虚部分别
C_real = real(poles);
C_imag = imag(poles);
[~, idx] = uniquetol([C_real; C_imag]', tol, 'ByRows', true);
poles = poles(idx);

num = 10;

threshold = 2e9;
% poles = remove_close_imag(poles, threshold);


% 提取实部，获取降序排序的索引
[~, idx] = sort(abs((poles)), 'descend');

% 按索引重排原数组
polesa = poles(idx);

poles = polesa;



% poles = [poles(1:20), poles(end-20:end)];
% poles = [poles(1:20)];


disp(['the init poles is ',num2str(poles)]);
disp(['the init poles num is ',num2str(length(poles))]);





   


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



    sparameterFit = getFittingData(numPorts,frequency,poles,residue,proportional,constant);

    rmse = getVectorFittingError(sparameter,sparameterFit);

    


    disp(['the poles of iteration is ',num2str(poles)]);
    disp(['the poles num is ',num2str(length(poles))]);
    disp(['VectorFiting rmse: ', num2str(rmse)]);


    poles = poles * frequencyAverage;
    residue = residue * frequencyAverage;
    proportional = proportional / frequencyAverage;




vfError =rmse;

end


function z_out = keep_max_real_for_unique_imag(z)
    % 对于一维复数数组 z，保留每个虚部中实部最大的那个复数
    % 输入: z - 一维复数数组（行向量或列向量）
    % 输出: z_out - 处理后的数组，形状与 z 相同

    % 空数组直接返回
    if isempty(z)
        z_out = z;
        return;
    end

    % 记录原始形状，以便最后恢复（例如行向量转置回来）
    original_shape = size(z);
    % 统一转为列向量方便处理
    z = z(:);

    % 获取虚部和实部
    imag_parts = imag(z);
    real_parts = real(z);

    % 找到所有唯一的虚部及其分组索引
    [unique_imag, ~, group_idx] = unique(imag_parts);

    % 预分配输出索引
    max_real_idx = zeros(length(unique_imag), 1);

    % 遍历每个虚部组，找到实部最大的那个元素
    for k = 1:length(unique_imag)
        % 当前虚部组的所有元素索引
        idx_in_group = find(group_idx == k);
        % 在当前组中找出实部最大的位置（第一个最大值）
        [~, max_pos] = max(real_parts(idx_in_group));
        % 全局索引
        max_real_idx(k) = idx_in_group(max_pos);
    end

    % 提取保留的复数
    z_out = z(max_real_idx);

    % 恢复原始形状（如果输入是行向量，则输出也为行向量）
    if original_shape(1) == 1 && length(original_shape) == 2
        z_out = z_out.';
    end
end

function filtered = remove_close_imag(poles, threshold)
    % poles   : 一维复数列向量或行向量
    % threshold: 虚部差的最小允许值（如 100）
    % filtered: 筛选后的复数向量，保持原顺序
    
    if isempty(poles)
        filtered = poles;
        return;
    end
    
    % 转为列向量方便处理
    original_size = size(poles);
    poles = poles(:);
    
    % 保留第一个点
    kept_idx = 1;
    last_imag = imag(poles(1));
    
    for i = 2:length(poles)
        if abs(imag(poles(i)) - last_imag) >= threshold
            kept_idx(end+1) = i;
            last_imag = imag(poles(i));
        end
    end
    
    filtered = poles(kept_idx);
    % 恢复原始维度（行/列）
    if isrow(original_size)
        filtered = filtered.';
    end
end