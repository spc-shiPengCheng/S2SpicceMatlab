clear all;
clc;
% 读取文件，自动识别分隔符（空格/Tab）
data11 = readtable('s22_result.txt');

% 如果文件没有标题行，可指定 'ReadVariableNames', false
% data = readtable('ac_vout.txt', 'ReadVariableNames', false);

% 提取各列
freq11 = data11{:,1};      % 频率 (Hz)
real1  = data11{:,2};      % 幅度 (线性)
imag1 = data11{:,4};     % 相位 (度)



% S_obj = sparameters("D:\EDA\data\S-parameter\test\HMC387MS8, IF Return Loss, LO = 400 MHz @ 13 dBm deembedded.s1p"); 
S_obj = sparameters("D:\EDA\data\S-parameter\test\A  LOW B HIGH  De-embedded  data.s2p");
freqRef = S_obj.Frequencies;
S_paramsFit = S_obj.Parameters;

plot(freqRef,squeeze(abs(S_paramsFit(2,2,:))), ':g');
hold on;
fitSpice = (real1 + 1j*(imag1));
plot(freqRef,abs(fitSpice),'b');
hold on;