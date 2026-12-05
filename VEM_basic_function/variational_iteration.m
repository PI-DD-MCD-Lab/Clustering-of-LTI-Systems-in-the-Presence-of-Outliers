
function param = variational_iteration(param_k, hyper, y, Phi)
%% Variational (blocked) coordinate ascent. 
%q() is factorized, we update each factor in turn. 
param = param_k; 
[N, n] = size(Phi); 



%% (a) Recompute q(theta)

% Compute precision matrix for theta. 
% Likelihood surface (- 2 log p(Y|theta) + const = 
% | [sD*Phi sD*Y]    [theta] |^2
% | [C      0   ]  * [-1   ] |

C = hyper.kernel.C(hyper.alpha, n); 
L = hyper.kernel.L(hyper.alpha, n); 
sqrtD = sqrt(param.stats.EZ/hyper.sigma2); 
R = triu(qr([bsxfun(@times, sqrtD, [Phi*L, y]) ; 
             eye(n), zeros(n, 1)])); 

param.theta.cholprec = R(1:n, 1:n)*C; 

cholcovAndMu = param.theta.cholprec\[eye(n), R(1:n, n+1)];
param.theta.cholcov = cholcovAndMu(1:n, 1:n); 
param.theta.mu = cholcovAndMu(1:n, n+1); 


param = updateParamStatsTheta(param, y, Phi); 



%% (b) Recompute q(z)
if hyper.type == 't'
    param.z.a = (hyper.nu + 1)/2;


    % b_i,z = d/2 + 1/(2 sigma^2) * E[(y_i-Phi_i*theta)' * (y_i-Phi_i*theta)]. 
    % E [Phi_i theta)' (Phi_i theta)] = E [Phi_i theta theta' Phi_i'] = ...
    % = Phi_i (mu mu' + cholcov cholcov') Phi_i' =
    % = (Phi_i mu)^2 + sum(Phi_i cholcov)^2

    param.z.b = hyper.nu/2 ...
        + 1/(2*hyper.sigma2) *  ...
        (  y.^2 - 2*y.*(Phi*param.theta.mu) + param.stats.EphithetaSq );

elseif hyper.type == 'b' 
    param.z.a = hyper.a + 1/2;
    param.z.b = hyper.b;
    param.z.k = - 1/(2*hyper.sigma2) *  ...
        (  y.^2 - 2*y.*(Phi*param.theta.mu) + param.stats.EphithetaSq );
elseif hyper.type == 'g'
    % no update
else 
    error('unknown noise model!'); 
end

param = updateParamStatsZ(param, hyper.type); 




end