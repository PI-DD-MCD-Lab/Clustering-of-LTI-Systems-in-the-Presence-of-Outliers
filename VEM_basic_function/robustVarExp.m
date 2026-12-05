



d = gaussDist;


y = 2*randn(1,1000)+2; 
N = size(y,2); 

outl = (rand(1,N)<0.01); 

yo = y; 
yo(:, outl) = yo(:, outl) + 100*randn(1, sum(outl));
% y = yo; 
%%


zeta0 = [0.4; 2; 2];

[~, priorMoments] = d.conjLogNorm(zeta0)
zt = zeta0; (zt(2)/2-zt(1)^2/(2*zt(3)))/(zt(3)*(zt(3)+1)/2)*(zt(3)+1)/(zt(3)-1)
% d.natParInv(priorMoments(1:2,:))
zetaPost = zeta0 + [sum(d.suffStat(y), 2); N]; 

[~, postMoments] = d.conjLogNorm(zetaPost); 
postMoments
tmp = d.natParInv(postMoments(1:2, :));
zt = zetaPost; (zt(2)/2-zt(1)^2/(2*zt(3)))/(zt(3)*(zt(3)+1)/2)*(zt(3)+1)/(zt(3)-1)
% [tmp(1); tmp(2)-tmp(1).^2]

 



a = 0.6;
b = 0.001; 

cz = 0*ones(1,N);
zetaVar = zeta0; 

for ii = 1:10
    % update q(z)
    [~, Ezeta] = d.conjLogNorm(zetaVar); % Compute E[zeta] through differentiation of log normalizer
    cz = log(d.baseMeas(yo)) + sum(Ezeta.*[d.suffStat(yo); ones(1,N)], 1); 
    
    % update q(zeta)
    Ez = Eskewbeta(a,b,cz); 
    zetaVar = zeta0 + sum(Ez.*[d.suffStat(yo); ones(1,N)], 2); 
    
end
    

[~, varMoments] = d.conjLogNorm(zetaVar); 
varMoments
tmp=d.natParInv(varMoments(1:2, :));
zt = zetaVar; (zt(2)/2-zt(1)^2/(2*zt(3)))/(zt(3)*(zt(3)+1)/2)*(zt(3)+1)/(zt(3)-1)
% [tmp(1); tmp(2)-tmp(1).^2]
%     
    
    
    