%function [pi0,beta] = stick_breaking(alpha, epsilon)
function [pi0,beta] = stick_breaking_truncate(alpha, dim)
%sample pi0 from stick-breaking distribution
%one can also sample pi0 from dirichlet distribution

%alpha: concentration parameter
%epsilon: tolerance 
beta = [];
pi0 = [];
total = 0.0;
 
while 1
    %rand(1)
    b = betarnd(1,alpha);
    %b = betarnd(1,1);
    beta = [beta;b];
    p = b*(1-total);
    pi0 = [pi0;p];
    total = total + p;
    %v = [v;b];
    %if 1-total< epsilon
    if size(pi0,1)==dim
        break
    end
    
end

end