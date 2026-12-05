function [val, der] = hypgeo1F1(a,b,z)
val = 1;
summand = 1;  
for ii = 1:100
%     val = val + summand;
    summand = summand .* z .* (a+ii-1) ./ (b+ii-1) / ii; 
    val = val + summand; 
    if all(abs(summand./val) < 1e-12)
        ii
        break
    end
end