

%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: This is a program.It is main function about matrix 
%%% vector fitting.
%%%%%%%%%%%%%%%%%%


close all;
clear all;
clc;





% % % load S parameter file
sparameterFileIndex = 12;
switch sparameterFileIndex
    case 1
        %laplace ok
        %control source ok
        %RLC ok
        S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC387MS8, IF Return Loss, LO = 400 MHz @ 13 dBm deembedded.s1p"); 
    case 2
        %laplace false
        %control source false
        %RLC false
        S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC214MS8 IF RL De-embedded.s1p");  
    case 3
        %laplace false
        %control source false
        %RLC true 50%
        S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC637BPM5E_SParameters_25C.s2p"); 
    case 4
        %laplace false
        %control source false
        %RLC false 50%
        S_obj = sparameters("D:\EDA\data\S-parameter\test\ADPA9002_SParameters.s2p"); 
    case 5
        %laplace false 50%
        %control source false 50%
        %RLC false 50%
        S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC634_s2p.s2p");
    case 6
        %laplace false
        %control source false
        %RLC false
        S_obj = sparameters("D:\EDA\data\S-parameter\test\ADL7078_Thru_SParameters.S2P");
    case 7
        %laplace true
        %control source false
        %RLC true
        S_obj = sparameters("D:\EDA\data\S-parameter\test\ADL9005ACPZN_SParameters_25C.s2p");
    case 8
        %laplace true
        %control source true
        %RLC true
        S_obj = sparameters("D:\EDA\data\S-parameter\test\GR321AD7LP103KW01.s2p");%true  5e-2
    case 9
        %laplace true
        %control source true
        %RLC true
        S_obj = sparameters("D:\EDA\data\S-parameter\test\ZRA21CR61E226ME01.s2p");
    case 10
        %laplace false 50%
        %control source true
        %RLC true
        S_obj = sparameters("D:\EDA\data\S-parameter\test\NFZ18SM121SN10.s2p");  
    case 11
        %laplace false 50%
        %control source true
        %RLC true
        S_obj = sparameters("D:\EDA\data\S-parameter\test\LQW18CN4N9D0H.s2p"); 
    case 12
        %laplace false 50%
        %control source true
        %RLC true
        S_obj = sparameters("D:\EDA\data\S-parameter\test\BLM02AX100SN1.s2p");
    case 13
        %laplace false 50%
        %control source true
        %RLC true
        S_obj = sparameters("D:\EDA\data\S-parameter\test\LQP01HV0N3B02.s2p");
    case 14
        %laplace true
        %control source true
        %RLC true
        S_obj = sparameters("D:\EDA\data\S-parameter\test\pdn.s7p");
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





%%%%%%resample of s parameter
% f_min = freq(1);              % Hz
% f_max = freq(end);            % Hz
% f_new = linspace((f_min), f_max, (101));  % 列向量
% 
% % % f_new=  [];
% % a = unique(sort([f_new, freq(maxComplexPolesReference)'],"descend"));
% % f_new = squeeze(a);
% S_paramsT = zeros(numportNum,numportNum,length(f_new))
% for index1 = 1:numportNum
%     for index2 = 1:numportNum
% 
%         a = S_params(index1,index2,:);
%         b = freq;
%          S_paramsT(index1,index2,:) = interp1(b,  squeeze(a), f_new, 'linear');  % 按行插值再转置
%     end
% end
% freq = f_new;
% frequencyNum = length(freq);  % frequency points num
% S_params = S_paramsT;
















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






%%% estimate vetcor fitting error auto
allLineMin = [];
for row = 1:numportNum
    for col = 1:numportNum
        allLineMin = [allLineMin,1e-2*max(abs((S_params(row,col,:))))];
    end
end

estimateError = mean(allLineMin(:));

%compute complex poles num and complex poles
[maxComplexPolesNum,maxComplexPolesReference] = computeComplexPolesNum(freq,S_params, 1e-2,1e-2);


%compute imag and real ratio used for pole real coefficient(damping ratio)
factor = sum(abs(imag(S_params(:,:,:))),"all")/sum(abs(real(S_params(:,:,:))),"all");






%setting vector fitting parameter
vectorFittingParameter = struct('numPorts', numportNum, ...
                                'frequency',freq, ...
                                'sparameter',S_params, ...
                                'realPolesNum' ,2, ...
                                'complexPolesnum' ,2, ...
                                'complexPolesRealCoefficient',factor,...
                                'isComputeComplexPoles',false,...
                                'dataPrecision', 1e-2,... 
                                'isProportional', false, ...
                                'isConstant', true,...
                                'isNormalFrequency', true,...
                                'iterationNum', 10,...
                                'fittingError',estimateError,...
                                'isWeight', true,...
                                'isDirectComputePoles', false,...
                                'isEnforcePolesStable',poleStable,...
                                'isRelax',true);






%save vector fitting error and poles num of iteration process
vfError = [];
poleNum = [];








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

end






%%%%%% plot poles and vector fitting error
disp(["The finial of poles num: ", num2str(length(poles))])
figure;
plot(poleNum,vfError,'o-');
xlabel("Poles Num");
xticks(poleNum);%设置横坐标只显示整数
ylabel("Fitting Error");
title("Fitting error iteration process");
hold on;
plot([poleNum(1), poleNum(end)], [vectorFittingParameter.fittingError, vectorFittingParameter.fittingError], '-', 'Color', 'red');
legend('Fitting error', 'Reference fitting error');


% poles = [-1.76175e+10 -1.60477e+10 -1.37021e+10 -4.46662e+09 -5.16252e+09 -1.01066e+10 -1.73333e+09 -8.02544e+09 -1.46408e+08 -4.99046e+06 -1.08223e+07 -8.68586e+09]';
% residue = [1.04528e+11 -4.56142e+11 7.11512e+11 -2.85133e+10 7.58213e+10 -1.46868e+12 6.40505e+06 -1.51454e+12 -1.1794e+07 56018.5 -118703 2.57261e+12;
%              -1.04528e+11 4.56142e+11 -7.11512e+11 2.85133e+10 -7.58213e+10 1.46868e+12 -6.40505e+06 1.51454e+12 1.1794e+07 -56018.5 118703 -2.57261e+12;
%              -1.04528e+11 4.56142e+11 -7.11512e+11 2.85133e+10 -7.58213e+10 1.46868e+12 -6.40505e+06 1.51454e+12 1.1794e+07 -56018.5 118703 -2.57261e+12;
%               1.04528e+11 -4.56142e+11 7.11512e+11 -2.85133e+10 7.58213e+10 -1.46868e+12 6.40505e+06 -1.51454e+12 -1.1794e+07 56018.5 -118703 2.57261e+12];
% constant = [0.193399, 0.806601, 0.806601, 0.193399];




%%%%%% get S parameter by vector fitting
S_paramsFit = getFittingData(numportNum,freq,poles,residue,proportional,constant);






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








if poleStable
    %%%%%%% estimate origin and vector fitting S parameter passive
    originDataPassive = isPassivityData(freq,S_params);
    fitDataPassive = isPassivityData(freq,S_paramsFit);

    % freqT = linspace(0,f_max*1.2,1001);

    % %%%%%%%% passivity enforce S parameter model,the S parameter model get by vector fitting
    [residueNew,constantNew] = passivityEnforceNew(numportNum,freq, ...
        poles,residue,proportional,constant,vectorFittingParameter.isProportional,vectorFittingParameter.isConstant,100);
    S_paramsFitPassivivty = getFittingData(numportNum,freq,poles,residueNew,proportional,constantNew);
    fitDataPassivePassivity = isPassivityData(freq,S_paramsFitPassivivty);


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










% %%%%%%% S parameter to Z parameter
% Z_params = s2z(S_params, z0);
% Z_paramsFit = s2z(S_paramsFit, z0);



%%%% write fitting S parameter
vfFileName = "vf.s"+num2str(numportNum)+"p";
rfwrite(S_paramsFit, freq, vfFileName, 'Format', 'RI', 'ReferenceResistance', z0);


if poleStable
    vfFileName = "vfPassivity.s"+num2str(numportNum)+"p";
    rfwrite(S_paramsFitPassivivty, freq, vfFileName, 'Format', 'RI', 'ReferenceResistance', z0);
end






% %%%%%%%% write generate spice netlist by S parameter model
% spiceFilePath = "./test.cir";
% write_spice_subcircuit_s(numportNum,z0,poles,residueNew,proportional, constantNew, spiceFilePath,"test", false);

spiceFilePath = "./testNewControl.cir";
write_spice_subcircuit_s_controlled_source(numportNum,z0,poles,residueNew,proportional, constantNew, spiceFilePath,"testNewControl");

spiceFilePath = "./testRLC.cir";
write_spice_subcircuit_s_RLC(numportNum,z0,poles,residueNew,proportional, constantNew, spiceFilePath,"testRLC");

% spiceFilePath = "./testLGCParallel.cir";
% write_spice_subcircuit_s_LGC_parallel(numportNum,z0,poles,residueNew,proportional, constantNew, spiceFilePath,"testLGCParallel");

spiceFilePath = "./testLaplace"+ sparameterFileIndex +".cir";
write_spice_subcircuit_s_Laplace(numportNum,z0,poles,residueNew,proportional, constantNew, spiceFilePath,"testLaplace"+ sparameterFileIndex);





S_paramsSpiceSim =[];
%%%%%%%%Run netlist of S parameter simulation by ngspice
% S_paramsSpiceSim = spiceNetlistSim(spiceFilePath, freq(1), freq(end), frequencyNum);








%plot S parameter include orginin and fitting and passivity and spice netlist
for i = 1:numportNum
    for j = 1:numportNum
        figure
        plot(freq,reshape(abs(S_params(i,j,:)),[1,size(S_params,3)]), '-b');
        hold on;

        plot(freq,reshape(abs(S_paramsFit(i,j,:)),[1,size(S_paramsFit,3)]), '-.r');
        hold on; 

        if poleStable
            plot(freq,reshape(abs(S_paramsFitPassivivty(i,j,:)),[1,size(S_paramsFitPassivivty,3)]), ':g');
        hold on; 
        end
        
        if ~isempty(S_paramsSpiceSim)
            plot(freq,reshape(abs(S_paramsSpiceSim(i,j,:)),[1,size(S_paramsSpiceSim,3)]), '-*w');
            hold on; 
        end
        legend('originDataS', 'fittingDataS', 'fittingDataPassivivtyS', 'spiceSim');




        figure
        plot(freq,reshape(real(S_params(i,j,:)),[1,size(S_params,3)]), '-b');
        hold on;

        plot(freq,reshape(real(S_paramsFit(i,j,:)),[1,size(S_paramsFit,3)]), '-.r');
        hold on; 

        if poleStable
            plot(freq,reshape(real(S_paramsFitPassivivty(i,j,:)),[1,size(S_paramsFitPassivivty,3)]), ':g');
        hold on; 
        end
        
        if ~isempty(S_paramsSpiceSim)
            plot(freq,reshape(real(S_paramsSpiceSim(i,j,:)),[1,size(S_paramsSpiceSim,3)]), '-*w');
            hold on; 
        end
        legend('originDataS-real', 'fittingDataS-real', 'fittingDataPassivivtyS-real', 'spiceSim-real');






        figure
        plot(freq,reshape(imag(S_params(i,j,:)),[1,size(S_params,3)]), '-b');
        hold on;

        plot(freq,reshape(imag(S_paramsFit(i,j,:)),[1,size(S_paramsFit,3)]), '-.r');
        hold on; 

        if poleStable
            plot(freq,reshape(imag(S_paramsFitPassivivty(i,j,:)),[1,size(S_paramsFitPassivivty,3)]), ':g');
        hold on; 
        end
        
        if ~isempty(S_paramsSpiceSim)
            plot(freq,reshape(imag(S_paramsSpiceSim(i,j,:)),[1,size(S_paramsSpiceSim,3)]), '-*w');
            hold on; 
        end
        legend('originDataS-imag', 'fittingDataS-imag', 'fittingDataPassivivtyS-imag', 'spiceSim-imag');
    end
end
