%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: vector fitting divide port one by one.
%%%%%%%%%%%%%%%%%%clear all;

clear all;
close all;
clc;




% % % load S parameter file
sparameterFileIndex = 1;
switch sparameterFileIndex
    case 1
        S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC387MS8, IF Return Loss, LO = 400 MHz @ 13 dBm deembedded.s1p"); 
    case 2
        S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC214MS8 IF RL De-embedded.s1p"); %spice 
    case 3
        S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC637BPM5E_SParameters_25C.s2p");%spice 
    case 4
        S_obj = sparameters("D:\EDA\data\S-parameter\test\ADPA9002_SParameters.s2p");%spice 
    case 5
        S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC634_s2p.s2p");%spice 
    case 6
        S_obj = sparameters("D:\EDA\data\S-parameter\test\ADL7078_Thru_SParameters.S2P");
    case 7
        S_obj = sparameters("D:\EDA\data\S-parameter\test\ADL9005ACPZN_SParameters_25C.s2p");
    case 8
        S_obj = sparameters("D:\EDA\data\S-parameter\test\GR321AD7LP103KW01.s2p");%true  5e-2
    case 9
        S_obj = sparameters("D:\EDA\data\S-parameter\test\ZRA21CR61E226ME01.s2p");
    case 10
        S_obj = sparameters("D:\EDA\data\S-parameter\test\NFZ18SM121SN10.s2p");  
    case 11
        S_obj = sparameters("D:\EDA\data\S-parameter\test\LQW18CN4N9D0H.s2p"); 
    case 12
        S_obj = sparameters("D:\EDA\data\S-parameter\test\BLM02AX100SN1.s2p");
    case 13
        S_obj = sparameters("D:\EDA\data\S-parameter\test\LQP01HV0N3B02.s2p");
    case 14
        S_obj = sparameters("D:\EDA\data\S-parameter\test\2bd5cc261cdbc0ea3cef457cf4d78181.s7p");
        % S_obj = sparameters("D:\EDA\data\S-parameter\test\deal101.s7p"); 
        % S_obj = sparameters("D:\EDA\data\S-parameter\test\dealLog101.s7p");
    otherwise
        
end


numportNum =S_obj.NumPorts;


% % % smooth s parameter
% for row = 1:numportNum
%     for col = 1:numportNum
%         S_obj.Parameters(row, col, :) = smooth(S_obj.Parameters(row, col, :));
%     end
% end


% % % 从对象中提取数据
S_params = S_obj.Parameters;  % S参数矩阵 (维度: 端口数 x 端口数 x 频率点数)
freq = S_obj.Frequencies;     % 频率点向量 (Hz)
z0 = S_obj.Impedance;         % 参考阻抗 (欧姆)

frequencyNum = length(freq);

% numportNum = 1;
% S_params = S_params(1,1,:);




% for i = 1:numportNum
%     for j = 1:numportNum
% 
% 
%         figure
%         plot(freq,reshape(real(S_params(i,j,:)),[1,frequencyNum]), '-b');
%         hold on;
%         plot(freq,reshape(imag(S_params(i,j,:)),[1,frequencyNum]), ':g');
%         hold on;
%         legend('originData-real', 'originData-imag');
%         % 
%         % figure
%         % plot(freq,reshape(imag(S_params(i,j,:)),[1,frequencyNum]), '-b');
%         % hold on;
%         % plot(freq,reshape(imag(S_paramsFit(i,j,:)),[1,frequencyNum]), ':g');
%         % hold on;
%         % legend('originData-real', 'fittingData-imag');
%     end
% end




% 检查互易性
    % tolerance = 1e-6;
    % isReciprocal = true;
    % 
    % for f = 1:frequencyNum
    %     S_f = S_params(:,:,f);
    %     diff = S_f - transpose(S_f);
    % 
    %     if max(abs(diff(:))) > tolerance
    %         isReciprocal = false;
    %         % fprintf('在频率 %.2f Hz 处不满足互易性\n', data.Frequencies(f));
    %         % fprintf('最大不对称度: %e\n', max(abs(diff(:))));
    %         break;
    %     end
    % end
    % 
    % disp(num2str(isReciprocal));




vectorFittingParameter = struct('numPorts', 1, ...
                                'frequency',freq, ...
                                'sparameter',S_params, ...
                                'realPolesNum' ,2, ...
                                'complexPolesnum' ,2, ...
                                'complexPolesRealCoefficient',1e-2,...
                                'isComputeComplexPoles',false,...
                                'dataPrecision', 1e-2,... 
                                'isProportional', false, ...
                                'isConstant', true,...
                                'isNormalFrequency', true,...
                                'iterationNum', 10,...
                                'fittingError',0.04,...
                                'isWeight', true,...
                                'isDirectComputePoles', false,...
                                'isEnforcePolesStable',true,...
                                'isRelax',true);



   % fit = rationalfit(S_obj,1,1,'TendsToZero',false);
   % 
   % [S11_fit, fit_freq] = freqresp(fit, freq);




vfError = [];


[maxRealPolesNum,maxComplexPolesNum] = getMaxPolesNum(freq,S_params);
% maxComplexPolesNum = 10

polesAll = cell(numportNum*numportNum, 1);
residueAll = cell(numportNum*numportNum, 1);
proportionalAll = zeros(numportNum*numportNum, 1);
constantAll = zeros(numportNum*numportNum, 1);
sparameterFitAll = zeros(numportNum, numportNum, frequencyNum);
for dim1 = 1:numportNum
    for dim2 = 1:numportNum
        vectorFittingParameter.sparameter = S_params(dim1, dim2, :);
        [poles,residue,proportional,constant, rms] = vectorFittingBaseScaleAImproveRelaxNormFrequencyWeight(vectorFittingParameter);
        
        sparameterFit = getFittingData(1,vectorFittingParameter.frequency,poles,residue,proportional,constant);
        sparameterFitAll(dim1, dim2, :) = sparameterFit;
        polesAll{(dim1 - 1)*numportNum + dim2, 1} = poles;
        residueAll{(dim1 - 1)*numportNum + dim2, 1} = residue;
        if vectorFittingParameter.isProportional
            proportionalAll((dim1 - 1)*numportNum + dim2, 1) = proportional;
        end
        if vectorFittingParameter.isConstant
            constantAll((dim1 - 1)*numportNum + dim2, 1) = constant;
        end
    end
end

rms = getVectorFittingError(vectorFittingParameter.sparameter,sparameterFitAll);

vfError = [vfError, rms];
vfErrorVariation = 1;
% while (rms > vectorFittingParameter.fittingError)
while (rms > vectorFittingParameter.fittingError && vectorFittingParameter.realPolesNum < 50)
    vectorFittingParameter.realPolesNum = vectorFittingParameter.realPolesNum + 1;
    if maxComplexPolesNum > vectorFittingParameter.complexPolesnum
        vectorFittingParameter.complexPolesnum = vectorFittingParameter.complexPolesnum + 1;
    end
    
    for dim1 = 1:numportNum
        for dim2 = 1:numportNum
            vectorFittingParameter.sparameter = S_params(dim1, dim2, :);
            [poles,residue,proportional,constant, rms] = vectorFittingBaseScaleAImproveRelaxNormFrequencyWeight(vectorFittingParameter);

            sparameterFit = getFittingData(1,vectorFittingParameter.frequency,poles,residue,proportional,constant);
            sparameterFitAll(dim1, dim2, :) = sparameterFit;
            polesAll{(dim1 - 1)*numportNum + dim2, 1} = poles;
            residueAll{(dim1 - 1)*numportNum + dim2, 1} = residue;
            if vectorFittingParameter.isProportional
                proportionalAll((dim1 - 1)*numportNum + dim2, 1) = proportional;
            end
            if vectorFittingParameter.isConstant
                constantAll((dim1 - 1)*numportNum + dim2, 1) = constant;
            end
        end
    end

    rms = getVectorFittingError(vectorFittingParameter.sparameter(1,1,:),sparameterFitAll(1,1,:));

    disp(["rms************: ", num2str(rms)])
    vfError = [vfError, rms];
    % if abs(vfError(end) - vfError(end-1)) < vectorFittingParameter.fittingError/10
    %     break;
    % end
end


% disp(["poles num: ", num2str(length(poles))])

figure
plot(1:length(vfError),vfError,'o-');



S_paramsFit = sparameterFitAll;



figure;
sigular = [];
for index = 1:frequencyNum
    S = svd(S_paramsFit(:,:,index));
    sigular = [sigular,max(S)];
end

plot([1:frequencyNum],sigular);


% originDataPassive = isPassivityData(freq,S_params);
% % 
% fitDataPassive = isPassivityData(freq,S_paramsFit,0);
% [residueNew,constantNew] = passivityEnforce(numportNum,freq, ...
    % poles,residue,proportional,constant,vectorFittingParameter.isProportional,vectorFittingParameter.isConstant,50);
% S_paramsFitPassivivty = getFittingData(numportNum,freq,poles,residueNew,proportional,constantNew);
% fitDataPassivePassivity = isPassivityData(freq,S_paramsFitPassivivty,0);

% figure;
% sigular = [];
% for index = 1:frequencyNum
%     S = svd(S_paramsFitPassivivty(:,:,index));
%     sigular = [sigular,max(S)];
% end

% plot([1:frequencyNum],sigular);
% if ~fitDataPassive
%     S_paramsFitPassive = passivityEnforceData(S_paramsFit);
%     fitDataEnforcePassive = isPassivityData(freq,S_paramsFitPassive);
% end




% Z_params = s2z(S_obj.Parameters, z0);
% Z_paramsFit = s2z(S_paramsFit, z0);


% vfFileName = "vf.s"+num2str(numportNum)+"p";
% rfwrite(S_paramsFit, freq, vfFileName, 'Format', 'RI', 'ReferenceResistance', z0);

% vfFileName = "vfPassivity.s"+num2str(numportNum)+"p";
% rfwrite(S_paramsFitPassivivty, freq, vfFileName, 'Format', 'RI', 'ReferenceResistance', z0);


% spiceFilePath = "./test.cir";
% write_spice_subcircuit_s(numportNum,z0,poles,residue,proportional, constant, spiceFilePath,"test", false);

% spiceFilePath = "./testNew.cir";
% write_spice_subcircuit_s_controlled_source(numportNum,z0,poles,residue,proportional, constant, spiceFilePath,"testNew");

% spiceFilePath = "./test.sp";
% write_spice_subcircuit_s_separate_port(numportNum,z0,polesAll,residueAll,proportionalAll, constantAll, spiceFilePath,"test", false);

spiceFilePath = "./testNew.sp";
write_spice_subcircuit_s_controlled_source_separate_port(numportNum,z0,polesAll,residueAll,proportionalAll, constantAll, spiceFilePath,"testNew");





for i = 1:1
    for j = 1:1
        figure
        plot(freq,reshape(abs(S_params(i,j,:)),[1,size(S_params,3)]), '-b');
        hold on;
        plot(freq,reshape(abs(S_paramsFit(i,j,:)),[1,size(S_paramsFit,3)]), ':g');
        hold on; 
        % plot(freq,reshape(abs(S_paramsFitPassivivty(i,j,:)),[1,size(S_paramsFitPassivivty,3)]), '-.r');
        % hold on; 
        % plot(freq,reshape(abs(S11_fit),[1,size(S_paramsFit(i,j,:),3)]), ':r');
        % hold on;
        % plot(freq,reshape(abs(S_paramsFitPassive(i,j,:)),[1,frequencyNum]), '-.r');
        % hold on;
        legend('originDataS', 'fittingDataS');
        % legend('originDataS', 'fittingDataS', "fittingDataPassiveS");

        % figure
        % loglog(freq,reshape(abs(S_params(i,j,:)),[1,size(S_params,3)]), '-b');
        % hold on;
        % loglog(freq,reshape(abs(S_paramsFit(i,j,:)),[1,size(S_paramsFit,3)]), ':g');
        % hold on;
        % legend('originDataSLoglog', 'fittingDataSLoglog');

        figure
        loglog(freq,reshape(abs(Z_params(i,j,:)),[1,frequencyNum]), '-b');
        hold on;
        loglog(freq,reshape(abs(Z_paramsFit(i,j,:)),[1,frequencyNum]), ':g');
        hold on;
        legend('originDataZ', 'fittingDataZ');
        % 
        % figure
        % loglog(freq,reshape(abs(Z_params(i,j,:)),[1,frequencyNum]), '-b');
        % hold on;
        % loglog(freq,reshape(abs(Z_paramsFit(i,j,:)),[1,frequencyNum]), ':g');
        % hold on;
        % legend('originDataZ', 'fittingDataZ');

        % figure
        % plot(freq,reshape(real(S_params(i,j,:)),[1,frequencyNum]), '-b');
        % hold on;
        % plot(freq,reshape(real(S_paramsFit(i,j,:)),[1,frequencyNum]), ':g');
        % hold on;
        % legend('originData-real', 'fittingData-real');
        % % 
        % figure
        % plot(freq,reshape(imag(S_params(i,j,:)),[1,frequencyNum]), '-b');
        % hold on;
        % plot(freq,reshape(imag(S_paramsFit(i,j,:)),[1,frequencyNum]), ':g');
        % hold on;
        % legend('originData-imag', 'fittingData-imag');
    end
end
