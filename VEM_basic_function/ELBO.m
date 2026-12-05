
function bound = ELBO(param, hyper, y, Phi) 
% ELBO = E_q log p(theta,v,y|alpha) - E_q log q(theta, v).

[N,n] = size(Phi);
    
%% E_q log p(theta,v,y|alpha) is decomposed into the priors and likelihood.

% theta prior
% [traceRdcEthetaSq] = hyper.kernel.traceProdR(param.stats.EthetaSq, hyper.alpha, n);
% [logdetC] = hyper.kernel.logdetC(hyper.alpha, n);
ElogpriorTheta = - 0.5 * alphaTargetHelper(hyper, param.stats.EthetaSq, hyper.alpha, n) - n/2*log(2*pi);

% z prior
if hyper.type == 't'
    ElogpriorZ = (hyper.nu/2-1) * param.stats.EsumlogZ - hyper.nu/2 * param.stats.EsumZ ...
                + N * (hyper.nu/2 * log(hyper.nu/2) - gammaln(hyper.nu/2) );
elseif hyper.type == 'b'
    ElogpriorZ = (hyper.a-1)*param.stats.EsumlogZ + (hyper.b-1)*param.stats.Esumlog1mZ - N*betaln(hyper.a, hyper.b); 
elseif hyper.type == 'g'
    ElogpriorZ = 0; 
else 
    error('unknown noise model!'); 
end
% likelihood
Eloglik = - 1/(2*(hyper.sigma2)) * (param.stats.EZ' * ( y.^2 - 2*y.*(Phi*param.theta.mu) + param.stats.EphithetaSq )) ...
     - N/2 * log(2*pi) + 0.5*param.stats.EsumlogZ - N/2 * log(hyper.sigma2);
 
% we have computed all components, so the ELBO is...
bound = ElogpriorTheta + ElogpriorZ + Eloglik...
                + param.stats.entropyTheta + param.stats.entropyZ; 
            
end
