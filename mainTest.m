%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: test case function.
%%%%%%%%%%%%%%%%%%
close all;
clear;
clc;


tic;

errorTestCaseIndexOfFitting = [];
errorTestCaseIndexOfPassive = [];


for testCaseIndex = 1:14

    close all;
    clearvars -except testCaseIndex errorTestCaseIndexOfFitting errorTestCaseIndexOfPassive
    clc;






    % % % load S parameter file
    sparameterFileIndex = testCaseIndex;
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



    %%%%%% plot sigular value of every matrix of frequency, is origin S parameter

    % figure;
    sigular = [];
    for index = 1:frequencyNum
        S = svd(S_params(:,:,index));
        sigular = [sigular,max(S)];
    end
    % plot([1:frequencyNum],sigular);
    % xlabel("Frequecny");
    % ylabel("The max sigular of matrix");
    % title("The max sigular of every frequency matrix(origin)");

    % if max(sigular) > 1
    %     disp(["The origin S parameter is active,don't need passivity enforce."]);
    % else
    %     disp(["The origin S parameter is passive,need passivity enforce."]);
    % end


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


    %compute imag and real ratio used for pole real coefficient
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

    vfErrorVariation = 1;
    while (rms > vectorFittingParameter.fittingError || isnan(rms))
        if maxComplexPolesNum > vectorFittingParameter.complexPolesnum
            vectorFittingParameter.complexPolesnum = vectorFittingParameter.complexPolesnum + 1;
        else
            vectorFittingParameter.realPolesNum = vectorFittingParameter.realPolesNum + 1;
        end

        [poles,residue,proportional,constant, rms] = vectorFittingBaseScaleAImproveRelaxNormFrequencyWeight(vectorFittingParameter);
        % disp(["poles num: ", num2str(length(poles))])
        vfError = [vfError, rms];
        poleNum = [poleNum, vectorFittingParameter.realPolesNum + 2*vectorFittingParameter.complexPolesnum];
        % if abs(vfError(end) - vfError(end-1)) < vectorFittingParameter.fittingError/10
        % break;
        % end
    end

    if vfError(end) > vectorFittingParameter.fittingError
        errorTestCaseIndexOfFitting = [errorTestCaseIndexOfFitting, testCaseIndex];
    end
    % assert(vfError(end) < vectorFittingParameter.fittingError, 'Fitting is not convergence.The testCase index is %d.', testCaseIndex);






    sigular = [];
    for index = 1:frequencyNum
        S = svd(S_params(:,:,index));
        sigular = [sigular,max(S)];
    end

    if max(sigular) > 1
        continue;
    else
        disp(["The origin S parameter is passive,need passivity enforce."]);
    end

    %%%%%%%% passivity enforce S parameter model,the S parameter model get by vector fitting
    [residueNew,constantNew] = passivityEnforceNew(numportNum,freq, ...
        poles,residue,proportional,constant,vectorFittingParameter.isProportional,vectorFittingParameter.isConstant,50);
    S_paramsFitPassivivty = getFittingData(numportNum,freq,poles,residueNew,proportional,constantNew);
    fitDataPassivePassivity = isPassivityData(freq,S_paramsFitPassivivty);


    %%%%%% plot sigular value of every matrix of frequency, is vector fitting and passivity enforce get S parameter
    sigular = [];
    for index = 1:frequencyNum
        S = svd(S_paramsFitPassivivty(:,:,index));
        sigular = [sigular,max(S)];
    end

    if max(sigular) > 1
        errorTestCaseIndexOfPassive = [errorTestCaseIndexOfPassive, testCaseIndex];
    end


end

if isempty(errorTestCaseIndexOfFitting)
    disp('All fitting is ok.');
else
    disp(['Fitting error' , errorTestCaseIndexOfFitting]);
end

if isempty(errorTestCaseIndexOfPassive)
    disp('All passive is ok.');
else
    disp(['passive error:']);
    disp([errorTestCaseIndexOfPassive]);
end

toc;




