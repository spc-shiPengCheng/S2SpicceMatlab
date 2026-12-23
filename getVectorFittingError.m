function rmse = getVectorFittingError(originData,fittingData)
%UNTITLED2 此处显示有关此函数的摘要
%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: get vector fitting error.
%%% Input parameters:
%%%     originData            ----    Scattering parameters of origin.
%%%     fittingData           ----    Scattering parameters of fitting.
%%% Output parameters:
%%%     rmse                  ----    Root-mean-square error.
%%%%%%%%%%%%%%%%%%

portNum = size(originData, 1);
frequencyNum = size(originData,3);

sum = 0;
for i = 1:portNum
    for j = 1:portNum
        for freq = 1:frequencyNum
            sum = sum + real(fittingData(i,j,freq) - originData(i,j,freq))^2;
            sum = sum + imag(fittingData(i,j,freq) - originData(i,j,freq))^2;
        end
    end
end

rmse = sqrt(sum/portNum/portNum/frequencyNum/2);


end