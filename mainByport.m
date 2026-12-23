%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: vector fitting divide port one by one.
%%%%%%%%%%%%%%%%%%
close all;
clear all;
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











% % % 从对象中提取数据
numportNum = S_obj.NumPorts;  %port num
S_params = S_obj.Parameters;  % S参数矩阵 (维度: 端口数 x 端口数 x 频率点数)
freq = S_obj.Frequencies;     % 频率点向量 (Hz)
z0 = S_obj.Impedance;         % 参考阻抗 (欧姆)
frequencyNum = length(freq);  % frequency points num






%compute complex poles num and complex poles
[maxComplexPolesNum,maxComplexPolesReference] = computeComplexPolesNum(freq,S_params, 1e-2);




%%%%%% plot sigular value of every matrix of frequency, is origin S parameter

figure;
sigular = [];
for index = 1:frequencyNum
    S = svd(S_params(:,:,index));
    sigular = [sigular,max(S)];
end
plot([1:frequencyNum],sigular);
xlabel("Frequecny");
ylabel("The max sigular of matrix");
title("The max sigular of every frequency matrix(origin)");

if max(sigular) > 1
    disp(["The origin S parameter is active,don't need passivity enforce."]);
else
    disp(["The origin S parameter is passive,need passivity enforce."]);
end





%%% decide whether enforce pole stable
poleStable = true;
if max(sigular) > 1.1
    poleStable = false;  

end











%save vector fitting error and poles num of iteration process
vfError = [];
poleNum = [];


poleAll = cell(numportNum*numportNum, 1);
residuseAll = cell(numportNum*numportNum, 1);
proportionalAll = zeros(numportNum*numportNum, 1);
ConstantaAll = zeros(numportNum*numportNum, 1);
sparameterFitAll = zeros(numportNum, numportNum, frequencyNum);

for portIndex1 = 1:numportNum
    for portIndex2 = 1:numportNum
        %%% estimate vetcor fitting error auto
        allLineMin = [];
        allLineMin = [allLineMin,1e-2*max(abs((S_params(portIndex1,portIndex2,:))))];
        estimateError = mean(allLineMin(:));



        %compute imag and real ratio used for pole real coefficient
        factor = sum(abs(imag(S_params(portIndex1,portIndex2,:))),"all")/sum(abs(real(S_params(portIndex1,portIndex2,:))),"all");



        %setting vector fitting parameter
        vectorFittingParameter = struct('numPorts', 1, ...
            'frequency',freq, ...
            'sparameter',S_params(portIndex1,portIndex2,:), ...
            'realPolesNum' ,2, ...
            'complexPolesnum' ,2, ...
            'complexPolesRealCoefficient',factor,...
            'isComputeComplexPoles',false,...
            'dataPrecision', 1e-2,...
            'isProportional', false, ...
            'isConstant', true,...
            'isNormalFrequency', true,...
            'iterationNum', 10,...
            'fittingError',0.04,...
            'isWeight', true,...
            'isDirectComputePoles', false,...
            'isEnforcePolesStable',poleStable,...
            'isRelax',true);



        %%%%%vector fitting iteration
        [poles,residue,proportional,constant, rms] = vectorFittingBaseScaleAImproveRelaxNormFrequencyWeight(vectorFittingParameter);
        vfError = [vfError, rms];
        poleNum = [poleNum, vectorFittingParameter.realPolesNum + 2*vectorFittingParameter.complexPolesnum];

        while (rms > vectorFittingParameter.fittingError || isnan(rms))
            % vectorFittingParameter.realPolesNum = vectorFittingParameter.realPolesNum + 1;
            if maxComplexPolesNum > vectorFittingParameter.complexPolesnum
                vectorFittingParameter.complexPolesnum = vectorFittingParameter.complexPolesnum + 1;
            else
                vectorFittingParameter.realPolesNum = vectorFittingParameter.realPolesNum + 1;
            end


            [poles,residue,proportional,constant, rms] = vectorFittingBaseScaleAImproveRelaxNormFrequencyWeight(vectorFittingParameter);
            vfError = [vfError, rms];
            poleNum = [poleNum, vectorFittingParameter.realPolesNum + 2*vectorFittingParameter.complexPolesnum];

            % if abs(vfError(end) - vfError(end-1)) < vectorFittingParameter.fittingError/10
            % break;
            % end
        end



        sparameterFit = getFittingData(1,vectorFittingParameter.frequency,poles,residue,proportional,constant);
        sparameterFitAll(portIndex1, portIndex2, :) = sparameterFit;


        poleAll{(portIndex1 - 1)*numportNum + portIndex2, 1} = poles;
        residuseAll{(portIndex1 - 1)*numportNum + portIndex2, 1} = residue;
        if vectorFittingParameter.isProportional
            proportionalAll((portIndex1 - 1)*numportNum + portIndex2, 1) = proportional;
        end
        if vectorFittingParameter.isConstant
            ConstantaAll((portIndex1 - 1)*numportNum + portIndex2, 1) = constant;
        end

    end
end


S_paramsFit = sparameterFitAll;






% 
% %%%%%% plot poles and vector fitting error
disp(["The finial of poles num: ", num2str(numel(poles))])
% figure;
% plot(poleNum,vfError,'o-');
% xlabel("Poles Num");
% xticks(poleNum);%设置横坐标只显示整数
% ylabel("Fitting Error");
% title("Fitting error iteration process");
% hold on;
% plot([poleNum(1), poleNum(end)], [vectorFittingParameter.fittingError, vectorFittingParameter.fittingError], '-', 'Color', 'red');
% legend('Fitting error', 'Reference fitting error');







%%%%%% plot sigular value of every matrix of frequency, is vector fitting get S parameter
figure;
sigular = [];
for index = 1:frequencyNum
    S = svd(S_paramsFit(:,:,index));
    sigular = [sigular,max(S)];
end
plot([1:frequencyNum],sigular);
xlabel("Frequecny");
ylabel("The max sigular of matrix");
title("The max sigular of every frequency matrix(vector fitting)");



S_paramsFitPassivivty = zeros(numportNum, numportNum, frequencyNum);

if poleStable
    %%%%%%% estimate origin and vector fitting S parameter passive
    originDataPassive = isPassivityData(freq,S_params);
    fitDataPassive = isPassivityData(freq,S_paramsFit);



    % %%%%%%%% passivity enforce S parameter model,the S parameter model get by vector fitting
    
    

    % for portIndex1 = 1:numportNum
    %     for portIndex2 = 1:numportNum
    %         [residueNew,constantNew] = passivityEnforceNew(1,freq, ...
    %             poleAll{(portIndex1 - 1)*numportNum + portIndex2},residuseAll{(portIndex1 - 1)*numportNum + portIndex2},proportional,ConstantaAll((portIndex1 - 1)*numportNum + portIndex2),vectorFittingParameter.isProportional,vectorFittingParameter.isConstant,100);
    % 
    %         residuseAll{(portIndex1 - 1)*numportNum + portIndex2}  = residueNew;
    %         ConstantaAll((portIndex1 - 1)*numportNum + portIndex2) = constantNew;
    % 
    %         S_paramsFitPassivivty1 = getFittingData(1,freq,(poleAll{(portIndex1 - 1)*numportNum + portIndex2}),(residuseAll{(portIndex1 - 1)*numportNum + portIndex2}),proportional,ConstantaAll((portIndex1 - 1)*numportNum + portIndex2));
    %         S_paramsFitPassivivty(portIndex1, portIndex2, :) = S_paramsFitPassivivty1;
    %     end
    % end
    % fitDataPassivePassivity = isPassivityData(freq,S_paramsFitPassivivty);

    [residueNew,constantNew] = passivityEnforceNewByPort(numportNum,freq, ...
                poleAll,residuseAll,proportional,ConstantaAll,vectorFittingParameter.isProportional,vectorFittingParameter.isConstant,100);

    residuseAll = residueNew;
    ConstantaAll = constantNew;
    S_paramsFitPassivivty = getFittingDataByPort(numportNum,freq,poleAll,residuseAll,proportional,ConstantaAll);

    %%%%% plot sigular value of every matrix of frequency, is vector fitting and passivity enforce get S parameter
    figure;
    sigular = [];
    for index = 1:frequencyNum
        S = svd(S_paramsFitPassivivty(:,:,index));
        sigular = [sigular,max(S)];
    end

    plot([1:frequencyNum],sigular);
    xlabel("Frequecny");
    ylabel("The max sigular of matrix");
    title("The max sigular of passivity enforce every frequency matrix(passivity enforce)");

else
    residueNew = residue;
    constantNew = constant;
end










%%% write fitting S parameter
vfFileName = "vf.s"+num2str(numportNum)+"p";
rfwrite(S_paramsFit, freq, vfFileName, 'Format', 'RI', 'ReferenceResistance', z0);


% if poleStable
%     vfFileName = "vfPassivity.s"+num2str(numportNum)+"p";
%     rfwrite(S_paramsFitPassivivty, freq, vfFileName, 'Format', 'RI', 'ReferenceResistance', z0);
% else
%     vfFileName = "vf.s"+num2str(numportNum)+"p";
%     rfwrite(S_paramsFit, freq, vfFileName, 'Format', 'RI', 'ReferenceResistance', z0);
% end




% %%%%%%%% write generate spice netlist by S parameter model
% spiceFilePath = "./test.cir";
% write_spice_subcircuit_s(numportNum,z0,poles,residueNew,proportional, constantNew, spiceFilePath,"test", false);

spiceFilePath = "./testNewControl.cir";
write_spice_subcircuit_s_controlled_source(numportNum,z0,poleAll,residuseAll,proportional, ConstantaAll, spiceFilePath,"testNewControl");

spiceFilePath = "./testRLC.cir";
write_spice_subcircuit_s_RLC(numportNum,z0,poleAll,residuseAll,proportional, ConstantaAll, spiceFilePath,"testRLC");
% 
% spiceFilePath = "./testLGCParallel.cir";
% write_spice_subcircuit_s_LGC_parallel(numportNum,z0,poles,residue,proportional, constant, spiceFilePath,"testLGCParallel");


spiceFilePath = "./testLaplace"+ sparameterFileIndex +".cir";
write_spice_subcircuit_s_Laplace(numportNum,z0,poleAll,residuseAll,proportional, ConstantaAll, spiceFilePath,"testLaplace"+ sparameterFileIndex);





S_paramsSpiceSim = [];
% S_paramsSpiceSim = spiceNetlistSim(spiceFilePath, freq(1), freq(end), frequencyNum);




%plot S parameter include orginin and fitting and passivity
for i = 1:1
    for j = 1:1
         figure
        plot(freq,reshape(abs(S_params(i,j,:)),[1,size(S_params,3)]), '-b');
        hold on;

        plot(freq,reshape(abs(S_paramsFit(i,j,:)),[1,size(S_paramsFit,3)]), '-.r');
        hold on; 

        if poleStable && ~isempty(S_paramsFitPassivivty)
            plot(freq,reshape(abs(S_paramsFitPassivivty(i,j,:)),[1,size(S_paramsFitPassivivty,3)]), ':g');
        hold on; 
        end
        
        if ~isempty(S_paramsSpiceSim)
            plot(freq,reshape(abs(S_paramsSpiceSim(i,j,:)),[1,size(S_paramsSpiceSim,3)]), '-*w');
            hold on; 
        end
        legend('originDataS', 'fittingDataS', 'fittingDataPassivivtyS');
    end
end
