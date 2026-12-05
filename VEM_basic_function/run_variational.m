
function [elbo, param_k, hyper_k, iterMax, elbo_hist, param_hist, hyper_hist, lambda] = ...
    run_variational(y, Phi, param_0, hyper_0, iterMin, iterMax, iterVarMax, overshootOptim, tol, N)

param_k = param_0;
hyper_k = hyper_0; 

iter = 1;
hyper_hist = cell(iterMax, 1); 
param_hist = cell(iterMax, iterVarMax); 
elbo_hist = NaN(iterMax , iterVarMax + 1);
done = false;  
while (~done && iter<=iterMax)
    %% Run a full iteration. 
    
    % (1) Do a few variational iterations to fit the variational posterior
    % approximation q(theta,v) to p(theta,v|y,alpha)
    
    % (2) Do an optimization over the ELBO to estimate alpha. 
    % Note: this does not necessarily improve the marginal likelihood p(y|alpha)! 
    % it maximizes Dkl(q(theta,z)||p(theta, z|y, alpha) + log p(y|alpha)
    % which (if modifying alpha makes the q fit better) could decrease it. 
    % However, this seems empirically unlikely... The current posterior is
    % optimized for the current alpha value, not others...
    % 
%     param_hist{1,1} = param_k; 
    iterVar = 1; 
    while (iterVar<=iterVarMax)
        %% (1) Variational iterations
        param_k = variational_iteration(param_k, hyper_k, y, Phi); 
        
        param_hist{iter, iterVar} = param_k; 
        elbo_hist(iter, iterVar) = ELBO(param_k, hyper_k, y, Phi); 
        iterVar = iterVar + 1; 
    end
    
    %% (2) ELBO optimization
    
    [hyper_k, elbo, lambda] = ELBO_optimize(param_k, hyper_k, y, Phi, ...
        overshootOptim(iter), elbo_hist(iter, iterVarMax)); 
    hyper_hist{iter} = hyper_k; 
    
    elbo_hist(iter, end) = elbo; 
    
    
    done = (iter>=iterMin) ...
            && ((elbo_hist(iter, end) - elbo_hist(iter-1, end))/N < tol); 
    
    iter = iter+1; 
end

iterMax = iter-1;
end