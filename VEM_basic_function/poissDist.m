function dist = poissDist

dist = struct();





dist.suffStat = @suffStat; 
dist.logNorm = @logNorm;
dist.natPar = @natPar; 
dist.natParInv = @natParInv; 
dist.baseMeas = @(x)1./factorial(x); 

dist.conjBaseMeas = @(eta)(eta<=0); 
dist.conjLogNorm = @conjLogNorm; 
dist.conjSuffStat = @conjSuffStat; 

end

function T = suffStat(x)

T = x;

end

function [A, der] = logNorm(eta)
% assert(all(eta<0), 'incorrect eta limits!');
A =  exp(eta); 

if nargout >= 2
    der = exp(eta); 
end
            
end

function eta = natPar(theta)
eta = log(theta); 
% assert(all(eta<0), 'incorrect eta limits!');
end


function theta = natParInv(eta)
theta = exp(eta);
% assert(all(eta<0), 'incorrect eta limits!');
end

function [B, der] = conjLogNorm(zeta)
B = gammaln(zeta(1,:)) - zeta(1,:)*log(zeta(2,:)); 

assert(all(zeta(1,:)>0 & zeta(2,:)>0), 'incorrect zeta limits!'); 

if nargout >= 2
    der = [psi(zeta(1,:))-log(zeta(2,:));
           -zeta(1,:)./zeta(2,:)];
end
end


function S = conjSuffStat(eta)

S = [eta; -logNorm(eta)];

end

