function [val, der] = hypgeo1F1R(a,b,z, tol, asymThres)
[a,b,z] = expandSizes([], a,b,z); 
if nargin<5
    asymThres = 20;
    if nargin<4
        tol = 1e-12;
    end
end
asym = (abs(z)>asymThres); 
val = zeros(size(z)); 
der = val; 
val(~asym) = hypgeo1F1R_small(a(~asym), b(~asym), z(~asym),tol); 
val(asym) = hypgeo1F1R_asymptotic(a(asym), b(asym), z(asym),tol); 

% [val1, der1] = hypgeo1F1R_small(a,b,z); 
% [val2, der2] = hypgeo1F1R_asymptotic(a,b,1./z);
% asym = (abs(z)>35); 
% val = val1;
% val(asym) = val2(asym);
% der = der1;
% der(asym) = der2(asym);





function [val, der] = hypgeo1F1R_small(a,b,z,tol)
summand = 1./cgamma(b);  
val = summand; 
for ii = 1:1000
%     val = val + summand;
    summand = summand .* z .* (a+(ii-1)) ./ (b+(ii-1)) / ii; 
    val = val + summand; 
    if all(abs(summand./val) < tol)
%         ii
        break
    end
end
ii
der = zeros(size(z)); 


function [val, der] = hypgeo1F1R_asymptotic(a,b,z,tol)
summand1 = exp(1i*pi*a).*z.^(-a) ./cgamma(b-a);
summand2 = exp(z).*z.^(a-b)./cgamma(a);  
  
val = summand1 + summand2; 
for ii = 1:10
%     val = val + summand;
    summand1 = summand1 ./ (-z) .* (a+(ii-1)) .* (1+a-b+(ii-1)) / ii; 
    summand2 = summand2 ./ z .* (b-a+(ii-1)) .* (1-a+(ii-1)) ./ ii;
%     assert(all(isfinite(val)))
    val = val + summand1 + summand2; 
%     assert(all(isfinite(val)))
    if all((abs(summand1) + abs(summand2))./abs(val) < tol | abs(summand1) + abs(summand2) == 0)
%         ii
        break
    end
end
ii
% assert(all(isfinite(val)))
der = zeros(size(z)); 