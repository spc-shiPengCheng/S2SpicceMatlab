%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: generate spice netlist by model parameter.
%%%%%%%%%%%%%%%%%%
poles = [-7.2035783996282091e+09, -2.1985354470302399e+07, -1.3891971574784257e+09+1j*3.6146378740036144e+09, -8.7949239009905028e+08+1j*1.0837788937376127e+09];
residueNew = [-4.4237376797486223e+07,-1.9189005785529508e+05,-2.3228919224446493e+08-4.0837710982626416e+07*1j,3.2562178578321211e+07-1j*8.5946211123457775e+06];
proportional = [];
constantNew = [9.2574688250731674e-03];

spiceFilePath = "./testLaplace.cir";
write_spice_subcircuit_s_Laplace(1,50,poles,residueNew,proportional, constantNew, spiceFilePath,"testLaplace");

freq = linspace(1e7,6e8,201);
S_paramsFit = getFittingData(1,freq,poles,residueNew,proportional,constantNew);
% S_paramsFit = real(S_paramsFit)*3.72 + 1j*imag(S_paramsFit) *3.46;





S_paramsFit = (S_paramsFit)*3.6;
S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC387MS8, IF Return Loss, LO = 400 MHz @ 13 dBm deembedded.s1p"); 
S_params = S_obj.Parameters;  % S参数矩阵 (维度: 端口数 x 端口数 x 频率点数)

Z_params = s2z(S_params, z0);
Z_paramsFit = s2z(S_paramsFit, z0);

y_params = s2y(S_params, z0);
y_paramsFit = s2y(S_paramsFit, z0);


for i = 1:numportNum
    for j = 1:numportNum
        figure
        plot(freq,reshape(abs(S_params(i,j,:)),[1,size(S_params,3)]), '-b');
        hold on;
        plot(freq,reshape(abs(S_paramsFit(i,j,:)),[1,size(S_paramsFit,3)]), '-.r');
        hold on; 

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

        figure
        loglog(freq,reshape(abs(y_params(i,j,:)),[1,frequencyNum]), '-b');
        hold on;
        loglog(freq,reshape(abs(y_paramsFit(i,j,:)),[1,frequencyNum]), ':g');
        hold on;
        legend('originDatay', 'fittingDatay');


        figure
        plot(freq,reshape(real(S_params(i,j,:)),[1,frequencyNum]), '-b');
        hold on;
        plot(freq,reshape(real(S_paramsFit(i,j,:)),[1,frequencyNum]), ':g');
        hold on; 
        legend('originData-real', 'fittingData-real', 'fittingDataPassivivtyS-real');
        % 
        figure
        plot(freq,reshape(imag(S_params(i,j,:)),[1,frequencyNum]), '-b');
        hold on;
        plot(freq,reshape(imag(S_paramsFit(i,j,:)),[1,frequencyNum]), ':g');
        hold on; 
        legend('originData-imag', 'fittingData-imag', 'fittingDataPassivivtyS-imag');
    end
end
