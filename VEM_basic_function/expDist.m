function dist = expDist

dist = struct();





dist.suffStat = @suffStat; 
dist.logNorm = @logNorm;
dist.natPar = @natPar; 
dist.natParInv = @natParInv; 
dist.baseMeas = @(x)double(x>=0); 

dist.conjBaseMeas = @(eta)(eta<=0); 
dist.conjLogNorm = @conjLogNorm; 
dist.conjSuffStat = @conjSuffStat; 

end

function T = suffStat(x)

T = x;

end

function [A, der] = logNorm(eta)
assert(all(eta<0), 'incorrect eta limits!');
A = - log(-eta); 

if nargout >= 2
    der = -1./eta; 
end
            
end

function eta = natPar(theta)
eta = -theta; 
assert(all(eta<0), 'incorrect eta limits!');
end


function theta = natParInv(eta)
theta = -eta;
assert(all(eta<0), 'incorrect eta limits!');
end

function [B, der] = conjLogNorm(zeta)
B = gammaln(1+zeta(2,:)) -(zeta(2,:)+1).*log(zeta(1,:)); 

assert(all(zeta(1,:)>0 & zeta(2,:)>-1), 'incorrect zeta limits!'); 

if nargout >= 2
    der = [(zeta(2,:)-1)./zeta(1,:);
           psi(1+zeta(2,:))-log(zeta(1,:))];
end
end


function S = conjSuffStat(eta)

S = [eta; -logNorm(eta)];

end

