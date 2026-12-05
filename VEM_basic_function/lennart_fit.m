function [ fit, loglik ] = lennart_fit( m0, mk, len, removeMean)
%LENNART_FIT Summary of this function goes here
%   Detailed explanation goes here
if nargin < 3
    len = 125; 
end
if nargin < 4
    removeMean = 1; 
end

[g0,~] = impulse(m0, len);
[gk,~] = impulse(mk, len);

meang0 = removeMean * mean(g0); 


fit = 100 *(1- sqrt( sum((gk-g0).^2) / sum((g0-meang0).^2) )); 

us = mk.UserData; 
if isempty(us)
    loglik = -inf;
else
    C = us{1};
    n = size(C,1); 
    if n<=len
        dg = (gk(1:n)-g0(1:n)); 
        z = C*dg(:);

        loglik = -.5*(z'*z) -.5*n*log(2*pi) + sum(log(abs(diag(C))));
    else
        loglik = -inf; 
    end
end

    

end

