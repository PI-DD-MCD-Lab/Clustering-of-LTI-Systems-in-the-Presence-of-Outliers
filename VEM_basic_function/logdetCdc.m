
function [val, grad, hess] = logdetCdc(alpha,d) 
val = (-alpha(1)*d/2) + log(alpha(2))*(-d*(d+1)/4) + log(1-alpha(3)^2)*(-(d-1)/2);

if nargout >= 2 % gradient
    grad = [-d/2, (-d*(d+1)/4)/alpha(2), -2*alpha(3)*(-(d-1)/2)/(1-alpha(3)^2)]; 
     if nargout >= 3 % hessian
         hess = diag([0, -(-d*(d+1)/4)/alpha(2)^2, ...
             (d-1)*(1+alpha(3)^2)/(1-alpha(3)^2)^2 ]);
     end
end

end