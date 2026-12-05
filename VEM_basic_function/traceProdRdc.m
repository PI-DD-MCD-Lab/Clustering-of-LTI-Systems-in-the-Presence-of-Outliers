
function [tr, grad, hess] = traceProdRdc(mat, alpha, n)
% compute tr(mat*Rdc(alpha,d)) efficiently. 

id = 1:n; 
Rdiagonal = exp(-alpha(1))/(1-alpha(3)^2) ...
    * alpha(2).^-id .* (1+alpha(3)^2).^(id>1 & id<n); 
RoffdiagonalTmp = -exp(-alpha(1))/(1-alpha(3)^2) ...
     * alpha(2).^(-id(1:end-1)-1/2);
Roffdiagonal = alpha(3)*RoffdiagonalTmp; 

tr = Rdiagonal*diag(mat) + 2*Roffdiagonal*diag(mat, 1);

if nargout >= 2 % gradient
    % c is easy
    derlogc = -tr;  % d/dx exp(-x) = -exp(-x), etc
    % lambda is alright
    derlambda = (Rdiagonal .* -id)*diag(mat)/alpha(2) ... d/dx(polynomial)...
        + 2*(Roffdiagonal .* (-id(1:end-1)-1/2))*diag(mat, 1)/alpha(2);
    % rho is a little trickier... 
    
    derrhoDiagonal = 2*alpha(3)*exp(-alpha(1))/(1-alpha(3)^2)^2 ...
        * (alpha(2).^(-id) .* 2.^(id>1 & id<n)); 
    derrhoOffdiagonal = -(1+alpha(3)^2)*exp(-alpha(1))/(1-alpha(3)^2)^2 ...
        * alpha(2).^(-id(1:end-1)-1/2);
    derrho = derrhoDiagonal*diag(mat) ...
        + 2*derrhoOffdiagonal*diag(mat, 1);
    
    grad = [derlogc, derlambda, derrho]; 
    







     if nargout >= 3 % hessian
        derlogclogc = tr; 

        derlambdalambda =  (Rdiagonal .* id .*(id+1) /alpha(2).^2) * diag(mat) ... d/dx(polynomial)...
            + 2*(Roffdiagonal .* (-id(1:end-1)-1/2) .*(-id(1:end-1)-3/2)/alpha(2).^2) * diag(mat, 1);
        
        derrhorhoDiagonal = 2*exp(-alpha(1)) * alpha(2).^(-id) ...
            .* (1+3*alpha(3)^2) / (1-alpha(3)^2)^3 .* (2.^(id>1 & id<n));
        derrhorhoOffdiagonal = -2*exp(-alpha(1)) * alpha(2).^(-id(1:end-1)-1/2) ...
            *alpha(3)*(3+alpha(3)^2) / (1-alpha(3)^2)^3; 
        
        derrhorho = derrhorhoDiagonal*diag(mat) ...
        + 2*derrhorhoOffdiagonal*diag(mat, 1);
        
        derlogclambda = -derlambda; 
        derlogcrho = -derrho; 
        
        derlambdarhoDiagonal = 2*alpha(3)*exp(-alpha(1))/(1-alpha(3)^2)^2 ...
            * (-id .* alpha(2).^(-id-1) .* 2.^(id>1 & id<n)); 
        derlambdarhoOffdiagonal = -(1+alpha(3)^2)*exp(-alpha(1))/(1-alpha(3)^2)^2 ...
            * ((-id(1:end-1)-1/2) .* alpha(2).^(-id(1:end-1)-3/2));
        derlambdarho = derlambdarhoDiagonal*diag(mat) ...
            + 2*derlambdarhoOffdiagonal*diag(mat, 1);
        
        
         hess = [derlogclogc, derlogclambda, derlogcrho; 
                    derlogclambda, derlambdalambda, derlambdarho;
                    derlogcrho, derlambdarho, derrhorho]; 
                
     end
end




end
