

function [val, grad, hess] = logdetCtc(alpha,d) 
alphaDC = [alpha(1), alpha(2), sqrt(alpha(2))]; 
switch nargout
    case 1
        val = logdetCdc(alphaDC,d);
    case 2
        [val, gradDC] = logdetCdc(alphaDC,d);
    case 3
        [val, gradDC, hessDC] = logdetCdc(alphaDC,d);
end
% value is correct. 

if nargout >= 2 % gradient needs to change
    grad = [gradDC(1), gradDC(2) + gradDC(3)/(2*sqrt(alpha(2)))]; 
    
    if nargout >= 3 % hessian
         hess = [hessDC(1,1), hessDC(2,1)+hessDC(3,1)/(2*sqrt(alpha(2)));
             hessDC(2,1)+hessDC(3,1)/(2*sqrt(alpha(2))), ...
             hessDC(2,2) + hessDC(2,3)/sqrt(alpha(2)) ...
             + hessDC(3,3)/(4*alpha(2)) - gradDC(3)/(4*alpha(2)^(3/2))]; 
    end
end

end