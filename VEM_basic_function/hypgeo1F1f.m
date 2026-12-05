function [val] = hypgeo1F1f(a,b,z)
[a,b,z] = expandSizes([], a,b,z); 
tol = 1e-12; 

alpha = zeros(size(z));
beta = ones(size(z));
gamma = ones(size(z)); 
val = ones(size(z)); 
conv = false; 
for ii = 1:100
    alpha = (alpha+beta).*ii.*(b+ii-1); 
    beta = beta.*(a+ii-1).*z; 
    gamma = gamma.*ii.*(b+ii-1); 
    valNew = (alpha + beta) ./ gamma;
    convNew = all(abs(valNew-val)<tol); 
    if conv && convNew
        break
    end
    conv = convNew;
%     assert(all(isfinite(valNew))); 
    val = valNew; 
%     assert(val
end
