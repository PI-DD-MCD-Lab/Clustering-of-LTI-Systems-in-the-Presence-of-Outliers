
function k_PSIS = compute_k_PSIS(param, hyper, y, Phi, numPSISsamples)
% persistent opt3; 
n = length(param.theta.mu);
N = length(y); 
C = hyper.kernel.C(hyper.alpha, n); 

% sample theta^i ~ q(theta)
rawrands =  randn(n, numPSISsamples); 
thetaSamples = param.theta.mu + param.theta.cholcov * rawrands; 
% compute log q(theta^i) 
%= -0.5 (theta - mu)^T P^-1 (theta-mu) - 0.5 log det P - log sqrt 2pi
logVariationalApprox = -0.5*sum(rawrands.^2,1) - sum(log(abs(diag(param.theta.cholcov)))) - n/2*log(2*pi);

% compute log p(theta^i)
logPrior = -0.5*sum( (C * thetaSamples).^2, 1) + sum(log(abs(diag(C)))) - n/2*log(2*pi); 


% compute log(p(y|theta^i))

Delta2 = (y-Phi*thetaSamples).^2/hyper.sigma2; 
if hyper.type == 't'
    logLikelihood = -(hyper.nu + 1)/2 * sum(log(1+Delta2/hyper.nu)) ...
        + N*(gammaln((hyper.nu+1)/2) - gammaln(hyper.nu/2) - 0.5*log(hyper.nu*pi*hyper.sigma2)); 
    

    
elseif hyper.type == 'b'
    logLikelihood = sum(log(hyp1f1g(hyper.a+0.5, hyper.a+hyper.b+0.5, -Delta2/2))) ...
        + N*(gammaln(hyper.a+0.5) + gammaln(hyper.a+hyper.b) - gammaln(hyper.a) - gammaln(hyper.a+hyper.b+0.5)...
        - 0.5*log(2*pi*hyper.sigma2)); 
    
elseif hyper.type == 'g'
   logLikelihood = -0.5*sum(Delta2, 1) - N/2*log(2*pi*hyper.sigma2);
else 
    error('unknown noise model!'); 
end

% IS weight computation
logISweights = logPrior + logLikelihood - logVariationalApprox;
logISweights = logISweights - logsumexp(logISweights);
ISweights = exp(logISweights); 

% Yao et al, sec. 2.1, computation of M
numLargest = ceil(max(numPSISsamples/5, 3*sqrt(numPSISsamples))); 

% choose M largest weights
[sortedISweights, idx] = sort(ISweights); 
largestWeights = sortedISweights(end-numLargest+1:end);
cutoff = sortedISweights(end-numLargest); 


% fit generalized pareto distribution
[k_PSIS, sigma] = gpdfitnew(largestWeights(:) - cutoff); 



end