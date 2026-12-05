function [mdls, descs, hyperpars, hyperpars_init] = varfir(y,u,m0,pars)
rng(1); 

% define default pars
iterMax = 5; 
iterVarMax = 2; 

doPlot = true; 

% generate data
N = 50;
tDOF = 4; 
noiseScale = .1; 


% Kernel choice

kernelCon = [];
% kernelCon = @TCcon;
% kernelCon = @Dcon; 


% ARX parameters
na = 0; 
nb = 20; 
nk = 1; 

d = na + nb;  %#ok<NASGU>

% Khax = 1;  


if nargin >= 4 && isstruct(pars)
    fn = fieldnames(pars); 
    for ii = 1:length(fn)
        eval([fn{ii} '= pars.' fn{ii}]); 
    end
end

d = na+nb; 
%%

% generate signals. 
if nargin == 0
    u = randn(N, 1);
    e = noiseScale*trnd(tDOF, N, 1); 
    [B0, A0] = butter(3, .3); 

    Ts=1; 
    y = lsim(tf([0 B0], A0, Ts), u) + lsim(tf(1, A0, Ts), e);
	m0 = idtf([B0], [A0], 1);
else
    A0 = m0.den;
    B0 = m0.num; 
    N = length(y); 
end

dat=iddata(y,u,Ts);



%conventional arx
try
    m1=arx(dat, [na nb nk]);
catch
    m1 = idtf(); 
end
%regularized arx with Gaussian prior and likelihood. 

%select hyperparameters with builtin method (Chen, Ljung, Ohlsson)
[lam, R, ker] = arxRegul(dat, [na nb nk], 'DC'); 
R=R*lam;
[Num,CovNum,sigma,KernelInfo,PR,Rt] = ...
regul_fir(dat,nb,nk,false,'DC',25e4,'fmincon');

opt=arxOptions; opt.Regularization.Lambda=lam; opt.Regularization.R=R/lam; 
m2 = arx(dat, [na nb nk], opt); 
% R=0; 

% Generate predictor matrix Phi.
Phi = zeros(N, na+nb);
for ii = 2:N
    nac = min(na, ii-1); 
    nbc = min(nb, ii-nk); 
    Phi(ii, 1:nac) = -y(ii-1:-1:ii-nac); 
    Phi(ii, na+1:na+nbc) = u(ii-nk:-1:ii-nbc-nk+1);
end

% frequentist MSE estimate. Just checking. 
thhat = (Phi.'*Phi)\Phi.'*y; 



%Bayesian Gaussian estimate. 
thPrecGauss = (Phi.'*Phi + R);
thCovGauss = inv(thPrecGauss); 
thMeanGauss = thPrecGauss\Phi.'*y; 
thPrecGaussChol = chol(thPrecGauss, 'lower'); 

% Estimate variance of noise. 
an = 1+N/2; 
bn = 1+(y' * y - thMeanGauss' * thPrecGauss * thMeanGauss)/2;  
sigma2Hat = bn/(an-1); 


hyper_0 = struct('logsigma2', log(sigma2Hat), ...
                'd', 5, ...
                'logc', ker.HyperParameter(3)-log(sigma), ...
                'lambda', ker.HyperParameter(1), ...
                'rho', ker.HyperParameter(2)...
                ); 
hyper_k = hyper_0; 

param_0 = struct('theta', ...
                    struct('mu', thMeanGauss, 'Lambda', thPrecGauss), ...
                'v', ...
                    struct('a', 1, 'b', ones(N,1))); 

param_k = param_0; 


iter = 1;
% alpha_hist = [alpha_0; NaN(iterMax, length(alpha_0))]; 
hyper_hist = cell(iterMax, 1); 
param_hist = cell(iterMax, iterVarMax); 
% resample_hist = [1;NaN(iterMax, 1)]; 
elbo_hist = [NaN(iterMax , iterVarMax + 1)]; 
% ESS_hist = [nSamples; NaN(iterMax, 1)]; 
done = false;  
while (~done && iter<=iterMax)
    % Run a full iteration. 
    % (1) Do a few variational iterations to fit the variational posterior
    % approximation q(theta,v) to p(theta,v|y,alpha)
    % (2) Do an optimization over the ELBO to estimate alpha. 
    % Note: this does not necessarily improve the marginal likelihood p(y|alpha)! 
    % it maximizes Dkl(q(theta,v)||p(theta, v|y, alpha) + log p(y|alpha)
    % which (if modifying alpha makes the q fit better) could decrease it. 
    % However, this seems empirically unlikely... The current posterior is
    % optimized for the current alpha value, not others...
    % 
    
    iterVar = 1; 
    while (iterVar<=iterVarMax)
        % (1) Variational iterations
        param = variational_iteration(param_k, hyper_k, y, Phi); 
        param_k = param; 
        
        param_hist{iter, iterVar} = param_k; 
        elbo_hist(iter, iterVar) = ELBO(param_k, hyper_k, y, Phi); 
        iterVar = iterVar + 1; 
    end
    
    % (2) ELBO optimization
    
    [hyper, elbo] = ELBO_optimize(param_k, hyper_k, y, Phi); 
    hyper_k = hyper; 
    hyper_hist{iter} = hyper; 
    
    elbo_hist(iter, end) = elbo; 
    iter = iter+1; 
end
%%
if doPlot
    clf(figure(55))
%     subplot(5,1, 1:3); 
elbo_histT = elbo_hist';

    plot(elbo_histT(:))
    hold on
    plot(1+iterVarMax:iterVarMax+1:(iterVarMax+1)*iterMax, ...
        elbo_histT(1+iterVarMax:iterVarMax+1:(iterVarMax+1)*iterMax), 'ko')
    xlabel('Iteration');
    ylabel('ELBO'); 
end
%%


disp('iterations finished');
disp('Start');
disp(hyper_0);
disp('End'); 
disp(hyper_k); 



end


function param = variational_iteration(param_k, hyper, y, Phi)
% Variational coordinate ascent. q() is factorized, we update each factor
% in turn. 
tmp=[]; 
param = param_k; 
tmp(1) = ELBO(param, hyper, y, Phi);
[n, p] = size(Phi); 

%(a) Recompute q(v)
param.v.a = (hyper.d + 1)/2;
% b_i,z = d/2 + 1/(2 sigma^2) * E[(y_i-Phi_i*theta)' * (y_i-Phi_i*theta)]. 
% TODO: optimize with square root form!


EthetaSq = param.theta.mu * param.theta.mu' + inv(param.theta.Lambda); 
Phi_perm = permute(Phi, [3 2 1]); 
Phi_trans_perm = permute(Phi_perm, [2 1 3]); 
EphithetaSq = permute(mtimes3(Phi_perm, mtimes3(EthetaSq, Phi_trans_perm)), [3 2 1]); 
param.v.b = hyper.d/2 ...
    + 1/(2*exp(hyper.logsigma2)) *  ...
    (  y.^2 - 2*y.*(Phi*param.theta.mu) + EphithetaSq );


tmp(2) = ELBO(param, hyper, y, Phi);




%(b) Recompute q(theta)

% compute expectation of q(v). 
Ev = (param.v.a ./ param.v.b); 
%Compute precision matrix for theta. 
% TODO: optimize with square root form!
param.theta.Lambda = symmetrize(...
                        1/exp(hyper.logsigma2) * Phi' * diag(Ev) * Phi ...
                            + Rdc([hyper.logc, hyper.lambda, hyper.rho], p));
%Compute mean of theta. 
param.theta.mu = param.theta.Lambda \ (Phi' * (exp(-hyper.logsigma2) * (Ev .* y))); 


tmp(3) = ELBO(param, hyper, y, Phi);

diff(tmp)
end


function [hyper, ELBOmax] = ELBO_optimize(param, hyper_k, y, Phi)
hyper = hyper_k; 


opt = optimoptions('fmincon','Algorithm','interior-point', 'TolX', 1e-10, 'Display', 'off');
hypernames = fieldnames(hyper);
hyperpar = zeros(length(hypernames), 1); 

for ii = 1:length(hypernames),
    hyperpar(ii) = hyper.(hypernames{ii}); 
end

hypermin = [-inf 1 -inf 0 -1];
hypermax = [inf inf inf 1 1];
hypercon = []; 
ELBObefore = ELBO(param, hyper, y, Phi); 

% Now we maximize the ELBO with respect to the correct parameters. 
[newhyperpar,ELBOmax, flag] = fmincon(@(x)ELBOtarget(x,hyper, hypernames, param, y, Phi),hyperpar, [],[],[],[], hypermin, hypermax, hypercon, opt);
ELBOmax = -ELBOmax; 
for ii = 1:length(hypernames),
    hyper.(hypernames{ii}) = newhyperpar(ii); 
end         

ELBOafter = ELBO(param, hyper, y, Phi); 

 [hypernames'; mat2cell(hyperpar', 1, ones(1, length(hyperpar)));mat2cell(newhyperpar', 1, ones(1, length(hyperpar)))]
 [ELBObefore, ELBOmax, ELBOafter]
end

function Asymm = symmetrize(A)
Asymm = .5*(A + A'); 
end

function out = ELBOtarget(hyperpar, hyperstruct, hypernames, param, y, Phi)
for ii = 1:length(hyperpar)
    hyperstruct.(hypernames{ii}) = hyperpar(ii); 
end
out = -ELBO(param, hyperstruct, y, Phi); 

end


function bound = ELBO(param, hyper, y, Phi)
% ELBO = E_q log p(theta,v,y|alpha) - E_q log q(theta, v).

[n, p] = size(Phi);

% Use persistent variables to speed up hyperparameter optimization. 
% Here we compute all hyperparameter-independent quantities *only* 
% if they are not already computed previously. 
persistent paramOld;
persistent EthetaSq EsumV EsumlogV EallSq entropyTheta entropyV;
if ~isequal(param, paramOld)
    EthetaSq = param.theta.mu * param.theta.mu' + inv(param.theta.Lambda); 
    EV = param.v.a ./ param.v.b; 
    EsumV = sum(EV);
    EsumlogV = sum( psi(param.v.a) - log(param.v.b)); 
    
    Phi_perm = permute(Phi, [3 2 1]); 
    Phi_trans_perm = permute(Phi_perm, [2 1 3]); 
    EphithetaSq = permute(mtimes3(Phi_perm, mtimes3(EthetaSq, Phi_trans_perm)), [3 2 1]);         
    EallSq = EV' * ( y.^2 - 2*y.*(Phi*param.theta.mu) + EphithetaSq ); 
    
    
    % Compute - E_q log(q) which is just the entropy. These guys
    % are independent of the hyperparameters but we are computing the exact
    % ELBO. 
    % -E_q(theta) log(q(theta))
    entropyTheta = p/2 * (1+log(2*pi)) - 0.5 * log(det(param.theta.Lambda)); 

    % -E_q(v) log(q(v))
    entropyV = p*param.v.a - sum(log(param.v.b)) + p*gammaln(param.v.a) ...
            + p*(1-param.v.a)*psi(param.v.a); 
        
    paramOld = param; 
end
    
%E_q log p(theta,v,y|alpha) is decomposed into the priors and likelihood.

% theta prior

ElogpriorTheta =  ...
    - 0.5 * trace(Rdc([hyper.logc, hyper.lambda, hyper.rho], p) * EthetaSq) ...
        - 0.5*log(2*pi) + logdetCdc([hyper.logc, hyper.lambda, hyper.rho], p);
 
% v prior

ElogpriorV = (hyper.d/2-1) * EsumlogV - hyper.d/2 * EsumV ...
            + n * hyper.d/2 * log(hyper.d/2) - n * log(gamma(hyper.d/2));

% likelihood

Eloglik = - 1/(2*exp(hyper.logsigma2)) * EallSq ...
     - p/2 * log(2*pi) + 0.5*EsumlogV - p/2*hyper.logsigma2; 


    
% we have computed all components, so the ELBO is...

bound = ElogpriorTheta + ElogpriorV + Eloglik...
                + entropyTheta + entropyV; 
end


% The covariance (P), precision (R) and cholesky precision (C) of the
% prior as a function of hyperparameters. 
% R = inv(P), C = chol(R, 'lower'); 
function P = Pdc(alpha,d) 
id = 1:d; 
P = exp(alpha(1)) * alpha(2).^abs(bsxfun(@plus, id, id')/2) ...
                        .* alpha(3).^abs(bsxfun(@minus, id, id'));
end

function R = Rdc(alpha,d) 
id = 1:d; 
R = exp(-alpha(1))/(1-alpha(3)^2)...
     * (diag(alpha(2).^-id .* (1+alpha(3)^2).^(id>1 & id<d))...
        - alpha(3)*diag(alpha(2).^(-id(1:end-1)-1/2), 1) ...
        - alpha(3)*diag(alpha(2).^(-id(1:end-1)-1/2), -1));
end

function C = Cdc(alpha,d) 
id = 1:d; 
C =  exp(-alpha(1)/2)...
     * (diag(alpha(2).^(-id/2) ./ sqrt(1-alpha(3)^2).^ (id<d))...
        - alpha(3)*diag(alpha(2).^(-id(2:end)/2), -1) / sqrt(1-alpha(3)^2));
end

function P = logdetCdc(alpha,d) 
P = (-alpha(1)*d/2) + log(alpha(2))*(-d*(d+1)/4) + log(1-alpha(3)^2)*(-(d-1)/2);
end