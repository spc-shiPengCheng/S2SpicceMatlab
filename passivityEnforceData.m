function passiveSparameter = passivityEnforceData(sparameter,threshold)
%UNTITLED2 此处显示有关此函数的摘要
%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: passivity enforce S parameter data.
%%% Input parameters:
%%%     sparameter            ----    Scattering parameters.
%%%     threshold             ----    The threshold of estimate singular.
%%% Output parameters:
%%%     passiveSparameter     ----    The scattering parameter matrix is passive.
%%%%%%%%%%%%%%%%%%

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