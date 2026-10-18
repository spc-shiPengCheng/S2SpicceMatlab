%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: passivity enforce S parameter data.
%%%%%%%%%%%%%%%%%%
function passiveSparameter = passivityEnforceData(sparameter,threshold)
%UNTITLED 此处显示有关此函数的摘要
%   此处显示详细说明

if nargin  < 2
    threshold = 1e-6;
end

passiveSparameter = sparameter;

for freq = 1:size(passiveSparameter, 3)
    [U,S,V] = svd(passiveSparameter(:,:,freq));
    if max(S(:)) > 1 + threshold
        for row = 1:size(S,1)
            for col = 1:size(S,2)
                if S(row,col) > 1 + threshold
                    S(row,col) = 1;
                end
            end
        end

        passiveSparameter(:,:,freq) = U * S * V';
    end
end



end