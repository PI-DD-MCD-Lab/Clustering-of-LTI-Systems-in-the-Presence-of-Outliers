



d = poissDist;

lambda0 = 3; 
y = poissrnd(lambda0, 1, 1000); 
N = size(y,2); 

outl = (rand(1,N)<0.05); 

yo = y; 
yo(:, outl) = yo(:, outl)*1e3;
% y = yo; 
%%



zeta0 = [1; 1];

[~, priorMoments] = d.conjLogNorm(zeta0)
% d.natParInv(priorMoments(1:2,:))
zetaPost = zeta0 + [sum(d.suffStat(y), 2); N]; 

[~, postMoments] = d.conjLogNorm(zetaPost) 
% [tmp(1); tmp(2)-tmp(1).^2]

 


a = 1.1;
b = 0.001; 

cz = 0*ones(1,N);
zetaVar = zeta0; 

for ii = 1:10
    % update q(z)
    [~, Ezeta] = d.conjLogNorm(zetaVar); % Compute E[zeta] through differentiation of log normalizer
    cz = log(d.baseMeas(yo)) + sum(Ezeta.*[d.suffStat(yo); ones(1,N)], 1); 
    
    % update q(zeta)
    Ez = Eskewbeta(a,b,cz);  
    Ez(isnan(Ez)) = 0; 
    zetaVar = zeta0 + sum(Ez.*[d.suffStat(yo); ones(1,N)], 2); 
    
end

[~, varMoments] = d.conjLogNorm(zetaVar)
%     
    
    
    