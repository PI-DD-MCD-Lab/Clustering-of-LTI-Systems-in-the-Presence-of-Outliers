function dist = gaussDist

dist = struct();





dist.suffStat = @suffStat; 
dist.logNorm = @logNorm;
dist.natPar = @natPar; 
dist.natParInv = @natParInv; 
dist.baseMeas = @(x)1/sqrt(2*pi); 

dist.conjBaseMeas = @(eta)(eta(2,:)<=0); 
dist.conjLogNorm = @conjLogNorm; 
dist.conjSuffStat = @conjSuffStat; 

end

function T = suffStat(x)

T = [x;x.^2];

end

function [A, der] = logNorm(eta)
assert(all(eta(2,:)<0), 'incorrect eta limits!');
A = -eta(1,:).^2./(4*eta(2,:)) - 0.5*log(-2*eta(2,:)); 

if nargout >= 2
    der = [-2.*eta(1,:)./(4*eta(2,:)); 
            eta(1,:).^2./(4*eta(2,:).^2) - 0.5./(eta(2,:))];
end
            
end

function eta = natPar(theta)
eta = [theta(1,:)./theta(2,:);  -0.5./theta(2,:)];
assert(all(eta(2,:)<0), 'incorrect eta limits!');
end


function theta = natParInv(eta)
theta = [-eta(1,:)./(2*eta(2,:)); -1./(2*eta(2,:))];
eta = [theta(1,:)./theta(2,:);  -0.5./theta(2,:)];
assert(all(eta(2,:)<0), 'incorrect eta limits!');
end

function [B, der] = conjLogNorm(zeta)
B = log(2).*(1+zeta(3,:)/2) + 0.5*log(pi) - 0.5*log(zeta(3,:)) + gammaln(0.5*(3+zeta(3,:)))...
    - 0.5*(3+zeta(3,:)).* log(zeta(2,:) - zeta(1,:).^2 ./ zeta(3,:)); 

assert(all(zeta(3,:)>=0 & zeta(1,:).^2 < zeta(2,:).*zeta(3,:)), 'incorrect zeta limits!'); 

if nargout >= 2
    der = [(3+zeta(3,:)).*zeta(1,:)./(zeta(2,:) .* zeta(3,:) - zeta(1,:).^2); 
           -0.5*(3+zeta(3,:)).*zeta(3,:)./(zeta(2,:) .* zeta(3,:) - zeta(1,:).^2);
           0.5*(log(2) - log(zeta(2,:)-zeta(1,:).^2 / zeta(3,:)) ...
               + psi(0.5*(3+zeta(3,:))) + 2./zeta(3,:) + (zeta(1,:).^2 ...
               + 3*zeta(2,:))./(zeta(2,:) .* zeta(3,:) - zeta(1,:).^2))];
end
end


function S = conjSuffStat(eta)

S = [eta; -logNorm(eta)];

end

