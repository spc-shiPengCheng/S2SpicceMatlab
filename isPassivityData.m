%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: estimate S parameter data is passive.
%%%%%%%%%%%%%%%%%%
function isPassive = isPassivityData(frequency,sparameterData,threshold)
%UNTITLED2 此处显示有关此函数的摘要
%   此处显示详细说明

if nargin  < 3
    threshold = 1e-6;
end

isPassive = true;

for freq = 1:size(sparameterData,3)
    singularValue = svd(sparameterData(:,:,freq));
    if max(singularValue) >1 + threshold
        isPassive = false;
        break;
    end
end



end