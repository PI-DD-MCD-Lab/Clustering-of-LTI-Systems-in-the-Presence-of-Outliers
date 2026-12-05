function [param_k, hyper_k, mdls, descs, lambda] = varfir4(y,u,m0,pars)
figDelta = 0;  %#ok<NASGU>
clearFigs = 1;  %#ok<NASGU>
doPlot = true; 
overshootOptim = @(iter).0;  

addpath outlier_robust_sysid_toolbox

% define default variational parameters
iterMax = 5000; 
iterMin = 50; 
iterVarMax = 1; 
iterProposal = 5; 


% generate data
N = 150;
tDOF = 3; 
noiseScale = .1; 

tol = 1e-3; 



% ARX parameters
na = 0; 
nb = 50; 
nk = 0; 

n = na + nb;  


nKers = 20; 
% kerName = 'multi'; 
% kerName = 'multiinv'; 
% kerName = 'DC';
kerName = 'TC'; 

noiseType = 'b'; 


% Khax = 1;  


if nargin >= 4 && isstruct(pars)
    fn = fieldnames(pars); 
    for ii = 1:length(fn)
        eval([fn{ii} '= pars.' fn{ii} ';']); 
    end
end

n = na+nb;  
%%

% tmp= cellfun(@(x)Cdc(x, n), mat2cell(combvec(0, linspace(.7, .99, sqrt(nKers)), linspace(.7, .96, sqrt(nKers)))', ones(nKers,1), 3),'un',0);
tmp= cellfun(@(x)Ctc(x, n), mat2cell(combvec(0, linspace(.6, .99, nKers))', ones(nKers,1), 2),'un',0);
% z= [0.4:0.05:0.95 0.99]; 
% nKers=length(z); 
% tmp= cellfun(@(x)Ctc(x, n), mat2cell(combvec(0, z)', ones(nKers,1), 2),'un',0); 

multiKernelChols=cat(3, tmp{:});
% for ii=0:7, 
%     multiKernelChols=cat(3,multiKernelChols, diag([zeros(1,na), ones(1,ii), zeros(1, nb-ii)])); 
%     nKers=nKers+1; 
% end
multiKernels = mtimes3(permute(multiKernelChols, [2 1 3]), multiKernelChols);


% generate signals. 
if nargin == 0
    rng(1); 
    u = randn(N, 1);
    e = noiseScale*trnd(tDOF, N, 1); 
%     e = noiseScale * randn(N, 1); 
    [B0, A0] = butter(3, .3); 

    Ts=1; 
    y = lsim(tf([B0], A0, Ts), u) + lsim(tf(1, A0, Ts), e);
	m0 = idtf(B0, A0, 1);
    
    
%         load('water_tank_data_paper'); 
%         y=y(501:end);
%         u=u(501:end);
%         N = length(y); 
else
%     A0 = m0.den;
%     B0 = m0.num; 
    N = length(y); 
end

dat=iddata(y,u,Ts);



%conventional arx
if ~isempty(m0)
    try
        m1=arx(dat, [na nb nk]);
    %     m1 = [];
    catch
        m1 = idtf(); 
    end
else 
    
    m1 = idtf();
end


if ~isempty(m0)
    %regularized arx with Gaussian prior and likelihood. 

    %select hyperparameters with builtin method (Chen, Ljung, Ohlsson)
    [lam, R] = arxRegul(dat, [na nb nk], 'TC'); 
    opt=arxOptions; opt.Regularization.Lambda=lam; opt.Regularization.R=R; 
    m2 = arx(dat, [na nb nk], opt); 
else 
    m2 = idtf();
end
% R=0; 

% Generate predictor matrix Phi.
Phi = zeros(N, na+nb);
for ii = 2:N
    nac = min(na, ii-1); 
    nbc = min(nb, ii-nk); 
    Phi(ii, 1:nac) = -y(ii-1:-1:ii-nac); 
    Phi(ii, na+1:na+nbc) = u(ii-nk:-1:ii-nbc-nk+1);
end
% Phi = Phi(na+nb+1:end, :);
% y = y(na+nb+1:end); 
% N = length(y); 




if ~isempty(m0)
    tic
    [g_st, Pst, nuhat, sigma_ls, hp] = reg_sysid_student(y,u,nb); 
    toc
    m4 = idtf(g_st', [1 zeros(1,length(g_st)-2)], 1); 
    set(m4, 'userdata', {Pst, nuhat, sigma_ls, hp}); 
else 
    m4 = idtf();
end

% compute initialization guess with simple robust regression 

% tic
[thRob, stats] = robustfit(Phi, y, 'cauchy', 2.4, 0); 
sigma2Hat = stats.s^2; 
cholprecHat = triu(qr(stats.R))/sqrt(sigma2Hat); 
% toc

switch lower(kerName)
case 'dc'
    ker = struct('name', 'DC', ...
                'alphanames', ['logc  '; 'lambda'; 'rho   '], ...
                'alphaInit', combvec([-5 5], [.75 .85 .95])', ...
                'alphaLB', [-inf 0 -1], ...
                'alphaUB', [+inf 1  1], ...
                'alphaCon', [], ...
                'alphaTarget', [],... % left empty -> compute automatically. Otherwise, include gradient and Hessian. 
                'C', @Cdc, ... % cholesky of inv. kernel function C(alpha,d) [note: does not necessarily need to be square.]% cholesky of kernel function C(alpha,d) [note: does not necessarily need to be square.]
                'L', @Ldc, ...
                'logdetC', @logdetCdc, ... % log-determinant of cholesky inverse kernel logdetC(alpha, d) + gradient + hessian. 
                'traceProdR', @traceProdRdc ...% R(mat, alpha, d) = trace(R(alpha,d)*mat) + gradient + hessian
                );
    ker.alphaInit(:,3) = sqrt(ker.alphaInit(:,2)); 
case 'tc'
    ker = struct('name', 'TC', ...
                'alphanames', ['logc  '; 'lambda'], ...
                'alphaInit', combvec([-5 5], [.75 .85 .95])', ...
                'alphaLB', [-inf 0 ], ...
                'alphaUB', [+inf 1 ], ...
                'alphaCon', [], ...
                'alphaTarget', [],... % left empty -> compute automatically. Otherwise, include gradient and Hessian. 
                'C', @Ctc, ... % cholesky of kernel function C(alpha,d) [note: does not necessarily need to be square.]
                'L', @Ltc, ...
                'logdetC', @logdetCtc, ... % log-determinant of cholesky inverse kernel logdetC(alpha, d) & gradient & hessian. 
                'traceProdR', @traceProdRtc ...% R(mat, alpha, d) = trace(R(alpha,d)*mat) & gradient & hessian
                );
 
case 'multiinv'
    ker = struct('name', 'multiinv', ...
                'alphanames', [], ...
                'alphaInit', .01*ones(1,nKers), ...
                'alphaLB', zeros(1, nKers), ...
                'alphaUB', [], ...
                'alphaCon', [], ...
                'alphaTarget', @(EthetaSq,alpha,n)alphaTargetMultiInv(multiKernels,multiKernelChols,EthetaSq, alpha,n),... % left empty -> compute automatically. Otherwise, include gradient and Hessian. 
                'C', @(alpha,n)multiKerHelper(alpha, n, multiKernelChols), ... % cholesky of kernel function C(alpha,d) [note: does not necessarily need to be square.]
                'L', @(alpha,n)inv(multiKerHelper(alpha, n, multiKernelChols)) ...
                );
    ker.alphanames = [repmat('alpha', nKers,1), char(arrayfun(@(x)sprintf('%i',x), (1:nKers)','un',0))]; 


case 'multi'
    for ii = 1:size(multiKernelChols, 3)
        multiKernelChols(:,:,ii) = inv(multiKernelChols(:,:,ii)'); 
    end
    multiKernels = mtimes3(permute(multiKernelChols, [2 1 3]), multiKernelChols);
    ker = struct('name', 'multi', ...
                'alphanames', [], ...
                'alphaInit', 100*ones(1,nKers), ...
                'alphaLB', zeros(1, nKers), ...
                'alphaUB', [], ...
                'alphaCon', [], ...
                'alphaTarget', @(EthetaSq,alpha,n)alphaTargetMulti(multiKernels,multiKernelChols,EthetaSq, alpha,n),... % left empty -> compute automatically. Otherwise, include gradient and Hessian. 
                'C', @(alpha,n)inv(multiKerHelper(alpha, n, multiKernelChols)), ... % cholesky of kernel function L(alpha,d) [note: does not necessarily need to be square.]
                'L', @(alpha,n)(multiKerHelper(alpha, n, multiKernelChols)) ...
                );
    ker.alphanames = [repmat('alpha', nKers,1), char(arrayfun(@(x)sprintf('%i',x), (1:nKers)','un',0))]; 
case 'custom'
    ker = customKerStruct; 
end



hyper_0 = struct(...'kernel', ker,...
                'sigma2', sigma2Hat, ...
                'nu', 5, ...
                'a', (5+1)/2, ...
                'b', 0.3, ...
                'alpha', [], ...
                'type', noiseType ...
                  ); 
              
hyper_0.kernel = ker; 



param_0 = struct('theta', ...
                    struct('mu', thRob, ...
                        'cholprec', cholprecHat,...
                        'cholcov', inv(cholprecHat)), ...
                'z', ...
                    struct('a', 2, 'b', 2*ones(N,1), 'k', 0)); 


param_0.stats.EZ = param_0.z.a ./ param_0.z.b; 
param_0.stats.EsumZ = sum(param_0.stats.EZ);
param_0.stats.EsumlogZ = sum( psi(param_0.z.a) - log(param_0.z.b));
param_0.stats.EthetaSq = param_0.theta.mu * param_0.theta.mu' + param_0.theta.cholcov * param_0.theta.cholcov';
param_0.stats.EphithetaSq = (Phi*param_0.theta.mu).^2 + sum((Phi*param_0.theta.cholcov).^2, 2);
param_0.stats.EallSq = param_0.stats.EZ' * ( y.^2 - 2*y.*(Phi*param_0.theta.mu) + param_0.stats.EphithetaSq ); 

tic
nu_grid = [2; 6];

for ii = 1:length(nu_grid)
    for jj = 1:size(hyper_0.kernel.alphaInit,1)
            hypInit{ii,jj} = hyper_0;  %#ok<AGROW>
            hypInit{ii,jj}.nu = nu_grid(ii); %#ok<AGROW>
            hypInit{ii,jj}.a = (nu_grid(ii)+1)/2; %#ok<AGROW>
            hypInit{ii,jj}.sigma2 = sigma2Hat;  %#ok<AGROW>
            hypInit{ii,jj}.alpha = hypInit{ii,jj}.kernel.alphaInit(jj,:); %#ok<AGROW>
            [elboInit(ii,jj), paramTunedInit{ii,jj}, hyperTunedInit{ii,jj}] = ...
                run_variational(y, Phi, param_0, hypInit{ii,jj}, iterProposal, iterProposal, 1, overshootOptim, tol, N);  %#ok<AGROW>

    end
end

[~, init_ind] = max(elboInit(:));
param_0 = paramTunedInit{init_ind}; 
hyper_0 = hyperTunedInit{init_ind}; 


            
            
            
[elbo, param_k, hyper_k, iterMax, elbo_hist, param_hist, hyper_hist, lambda] = ...
    run_variational(y, Phi, param_0, hyper_0, iterMin, iterMax, iterVarMax, overshootOptim, tol, N);  %#ok<ASGLU>

if(toc>1)
    toc
end

%% illustrate output
if doPlot && ~isempty(m0)
    varfirPlot; 
end
%%


fprintf('Finished after %i iterations.\n', iterMax);

if hyper_k.type == 't'
    str = '                    sigma2         nu ';
    for ii = 1:size(ker.alphanames,1)
        str = [str '      ' ker.alphanames(ii,:)]; %#ok<AGROW>
    end

    disp(str); 
    fprintf('Initial hyper:')
    disp([hypInit{init_ind}.sigma2, hypInit{init_ind}.nu, hypInit{init_ind}.alpha]);
    fprintf('Final hyper:  '); 
    disp([hyper_k.sigma2, hyper_k.nu, hyper_k.alpha]);
    fprintf('\n'); 
elseif hyper_k.type == 'b'
    str = '                    sigma2         a           b  ';
    for ii = 1:size(ker.alphanames,1)
        str = [str '      ' ker.alphanames(ii,:)]; %#ok<AGROW>
    end

    disp(str); 
    fprintf('Initial hyper:')
    disp([hypInit{init_ind}.sigma2, hypInit{init_ind}.a, hypInit{init_ind}.b, hypInit{init_ind}.alpha]);
    fprintf('Final hyper:  '); 
    disp([hyper_k.sigma2, hyper_k.a, hyper_k.b, hyper_k.alpha]);
    fprintf('\n'); 
end

m3 = idpoly( [1 param_k.theta.mu(1:na)' zeros(1,nb+nk-1)],[zeros(1,nk), param_k.theta.mu(na+1:na+nb)'],[],[],[], hyper_k.sigma2*min(100, hyper_k.nu/max(hyper_k.nu-2,0)), Ts); 

set(m3, 'userdata', {param_k.theta.cholprec, hyper_k.nu, hyper_k.sigma2, hyper_k.alpha}); 

mdls = {m0, m1, m2, m3, m4};
descs = {'True', 'LS', 'Regul. LS', 'Regul. Student''s T', 'Regul Giulio'}; 


end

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


function param = variational_iteration(param_k, hyper, y, Phi)
%% Variational (blocked) coordinate ascent. 
%q() is factorized, we update each factor in turn. 
param = param_k; 
[N, n] = size(Phi); 

%% (a) Recompute q(z)
if hyper.type == 't'
    param.z.a = (hyper.nu + 1)/2;


    % b_i,z = d/2 + 1/(2 sigma^2) * E[(y_i-Phi_i*theta)' * (y_i-Phi_i*theta)]. 
    % E [Phi_i theta)' (Phi_i theta)] = E [Phi_i theta theta' Phi_i'] = ...
    % = Phi_i (mu mu' + cholcov cholcov') Phi_i' =
    % = (Phi_i mu)^2 + sum(Phi_i cholcov)^2

    param.z.b = hyper.nu/2 ...
        + 1/(2*hyper.sigma2) *  ...
        (  y.^2 - 2*y.*(Phi*param.theta.mu) + param.stats.EphithetaSq );


    %update the (oversufficient) statistics.
    param.stats.EZ = param.z.a ./ param.z.b; % [N|1]
    param.stats.EsumZ = sum(param.stats.EZ); %[1|1]
    param.stats.EsumlogZ = sum( psi(param.z.a) - log(param.z.b)); % [1|1]
    param.stats.entropyZ = N*param.z.a - sum(log(param.z.b)) ...
        + N*gammaln(param.z.a) + N*(1-param.z.a)*psi(param.z.a);  % E -log q(z) [1|1]
elseif hyper.type == 'b' 
    param.z.a = hyper.a + 1/2;
    param.z.b = hyper.b;
    param.z.k = - 1/(2*hyper.sigma2) *  ...
        (  y.^2 - 2*y.*(Phi*param.theta.mu) + param.stats.EphithetaSq );
    [EZ, ElogZ, Elog1mZ, logNormConst] = Eskewbeta(param.z.a, param.z.b, param.z.k); 
    param.stats.EZ = EZ;
    param.stats.EsumZ = sum(param.stats.EZ); %[1|1]
    param.stats.EsumlogZ = sum(ElogZ); % [1|1]
    param.stats.Esumlog1mZ = sum(Elog1mZ); % [1|1]
    param.stats.entropyZ = -sum((param.z.a-1) .* ElogZ + (param.z.b-1) .* Elog1mZ + param.z.k .* EZ - logNormConst);  % E -log q(z) [1|1]
    
else 
    error('unknown noise model!'); 
end



%% (b) Recompute q(theta)

% compute expectation of z. 
% Compute precision matrix for theta. 
%min | [sD*Phi sD*Y]    [theta] |^2
%    | [C      0   ]  * [-1   ] |
C = hyper.kernel.C(hyper.alpha, n); 
L = hyper.kernel.L(hyper.alpha, n); 
sD = sqrt(param.stats.EZ/hyper.sigma2); 
R = triu(qr([bsxfun(@times, sD, [Phi*L, y]) ; 
             eye(n), zeros(n, 1)])); 

param.theta.cholprec = R(1:n, 1:n)*C; 

cholcovAndMu = param.theta.cholprec\[eye(n), R(1:n, n+1)];
param.theta.cholcov = cholcovAndMu(1:n, 1:n); 
param.theta.mu = cholcovAndMu(1:n, n+1); 



%update the (oversufficient) statistics.
param.stats.EthetaSq = cholcovAndMu*cholcovAndMu'; % E theta theta' [n|n]
param.stats.EphithetaSq = (Phi*param.theta.mu).^2 + sum((Phi*param.theta.cholcov).^2, 2); % E (Phi_i theta)^2 [N|1]
param.stats.EallSq = param.stats.EZ' * ( y.^2 - 2*y.*(Phi*param.theta.mu) + param.stats.EphithetaSq );% [1|1]
param.stats.entropyTheta = n/2 * (1+log(2*pi)) - sum(log(abs(diag(param.theta.cholprec))));  % E log p(theta) [1|1]


end




function [hyper, ELBOmax, lambda] = ELBO_optimize(param, hyper_k, y, Phi, overshootOptim, currentELBO)
hyper = hyper_k; 
persistent opt; 

% compute some useful quantities. See ELBO()
[N, n] = size(Phi); 



if hyper.type == 't'
    % optimize sigma^2; explicit expression.
    hyper.sigma2 = param.stats.EallSq/N;

    % optimize nu; explicit approximate expression (by inspection)
    % accurate within 0.01 of the correct optimum. 
    ebar = (param.stats.EsumZ-param.stats.EsumlogZ)/N;
    hyper.nu = 1/(ebar-1) + .44*(1-2*atan(ebar/2.3)/pi); 
elseif hyper.type == 'b'
%     warning('todo!'); 
    hyper.sigma2 = param.stats.EallSq/N;
    logExpectedPriorZ = @(a,b) (a-1)*param.stats.EsumlogZ + (b-1)*param.stats.Esumlog1mZ ...
        - N*betaln(a,b); % 
    % only optimize a 
    
    a = fminsearch(@(a)-logExpectedPriorZ(a, hyper.b), hyper.a);
    if isscalar(a)
        hyper.a = a;
    end
        
%     ab = fminsearch(@(ab)-logExpectedPriorZ(ab(1), ab(2)), [hyper.a, hyper.b]);
%     if numel(ab)==2
%         hyper.a = ab(1);
%         hyper.b = ab(2); 
%     end
    
else 
    error('unknown noise model!'); 
end

% optimize alpha. 

% if the target function is explicitly specified, pick it. Else use helper
target = @(alpha) alphaTargetHelper(hyper, param.stats.EthetaSq, alpha, n);


if isempty(opt)
    if isempty(hyper.kernel.alphaCon) 
    opt = optimoptions('fmincon',...
        'Algorithm','trust-region-reflective', ...
        ...'Algorithm','interior-point', ...
        'SpecifyObjectiveGradient', true, 'HessianFcn','objective', ...
        'OptimalityTolerance', 1e-8, 'FunctionTolerance', 1e-8, 'Display', 'off'...
        );
    else
    opt = optimoptions('fmincon',...
        ...'Algorithm','trust-region-reflective', ...
        'Algorithm','interior-point', ...
        ...'SpecifyObjectiveGradient', true, 'HessianFcn','objective', ...
        'OptimalityTolerance', 1e-5, 'FunctionTolerance', 1e-5, 'Display', 'off'...
        );
    end
end

[newalpha, ~, ~, ~, lambda] = fmincon(target, hyper.alpha, [],[],[],[], ...
        hyper.kernel.alphaLB, hyper.kernel.alphaUB, hyper.kernel.alphaCon, ...
        opt);
        


% possibly, do a larger jump in order to improve convergence speed. 
corralpha = newalpha + overshootOptim*(newalpha-hyper.alpha); 
hyper.alpha = corralpha; 
ELBOcorr = ELBO(param, hyper, y, Phi);
% do not do a larger jump if it decreases ELBO. 
% This ensures convergence to a local extremum
% even though we are not maximizing in a strict
% sense.  We are however, increasing the bound. 
if (ELBOcorr <= currentELBO) 
    hyper.alpha = newalpha; 
    ELBOmax = ELBO(param, hyper, y, Phi);
else
    ELBOmax = ELBOcorr; 
end

 

end

function [val, grad, hess] = alphaTargetHelper(hyper, EthetaSq, alpha, n)

if isempty(hyper.kernel.alphaTarget)
    if nargout==1
        valTr = hyper.kernel.traceProdR(EthetaSq, alpha, n);
        valDet = hyper.kernel.logdetC(alpha, n); 

        val  = valTr  - 2*valDet; 
    else
        [valTr, gradTr, hessTr] = hyper.kernel.traceProdR(EthetaSq, alpha, n);
        [valDet, gradDet, hessDet] = hyper.kernel.logdetC(alpha, n); 

        val  = valTr  - 2*valDet; 
        grad = gradTr - 2*gradDet; 
        hess = hessTr - 2*hessDet; 
    end
else
    if nargout==1
        val = hyper.kernel.alphaTarget(EthetaSq, alpha, n);
    else
        [val, grad, hess] = hyper.kernel.alphaTarget(EthetaSq, alpha, n);
    end
end


end




function bound = ELBO(param, hyper, y, Phi) %#ok<INUSL>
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
else 
    error('unknown noise model!'); 
end
% likelihood
Eloglik = - 1/(2*(hyper.sigma2)) * param.stats.EallSq ...
     - N/2 * log(2*pi) + 0.5*param.stats.EsumlogZ - N/2 * log(hyper.sigma2);
 
% we have computed all components, so the ELBO is...
bound = ElogpriorTheta + ElogpriorZ + Eloglik...
                + param.stats.entropyTheta + param.stats.entropyZ; 
            
end


% The covariance (P), precision (R) and cholesky precision (C) of the
% prior as a function of hyperparameters. 
% R = inv(P), C = chol(R); 

function P = Pdc(alpha,n) 
id = 1:n; 
P = exp(alpha(1)) * alpha(2).^abs(bsxfun(@plus, id, id')/2) ...
                        .* alpha(3).^abs(bsxfun(@minus, id, id'));
end

function R = Rdc(alpha,n) 
id = 1:n; 
R = exp(-alpha(1))/(1-alpha(3)^2)...
     * (diag(alpha(2).^-id .* (1+alpha(3)^2).^(id>1 & id<n))...
        - alpha(3)*diag(alpha(2).^(-id(1:end-1)-1/2), 1) ...
        - alpha(3)*diag(alpha(2).^(-id(1:end-1)-1/2), -1));
end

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

function C = Cdc(alpha,n) 
id = 1:n; 
C =  exp(-alpha(1)/2)...
     * (diag(alpha(2).^(-id/2) ./ sqrt(1-alpha(3)^2).^ (id<n))...
        - alpha(3)*diag(alpha(2).^(-id(2:end)/2), 1) / sqrt(1-alpha(3)^2));
end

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


function [tr, grad, hess] = traceProdRtc(mat, alpha, n) 

alphaDC = [alpha(1), alpha(2), sqrt(alpha(2))]; 
switch nargout
    case 1
        tr = traceProdRdc(mat,alphaDC,n);
    case 2
        [tr, gradDC] = traceProdRdc(mat,alphaDC,n);
    case 3
        [tr, gradDC, hessDC] = traceProdRdc(mat,alphaDC,n);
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

function C = Ctc(alpha, n) 
C = Cdc([alpha(1), alpha(2), sqrt(alpha(2))], n);
end

function L = Ltc(alpha, n)
L = inv(Ctc(alpha, n));
end


function L = Ldc(alpha, n)
L = inv(Cdc(alpha, n));
end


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

function [val, grad, hess] = alphaTargetMulti(multiKernels,multiKernelChols,EthetaSq, alpha,n)
nKers = size(multiKernels,3); 

L = triu(qr(reshape(permute(bsxfun(@times, reshape(sqrt(alpha),[1 1 nKers]), multiKernelChols), [2 1 3]), [n n*nKers])')); 
L=L(1:n, 1:n); 
C = inv(L); % triangular, this is kinda ok
Pinv = C*C'; 
PinvEthetaSq = Pinv*EthetaSq; % P_j^{-1} EthetaSq

val = trace(PinvEthetaSq) + sum(log(abs(diag(L))))*2; % F(alpha) = Tr[P(alpha)^-1 EthetaSq] + log det P(alpha)

if nargout>1
    traceIndex = bsxfun(@plus, 1:(n+1):(n^2), (0:nKers-1)'*n^2); 
    PinvP_j = mtimes3(Pinv, multiKernels); % P(alpha)^-1 P_j
    
    PinvP_jPinvEthetaSq = mtimes3(PinvP_j, PinvEthetaSq); 
    
    
    grad = -sum(PinvP_jPinvEthetaSq(traceIndex), 2) + sum(PinvP_j(traceIndex), 2); 
% = -tr(P^-1 P_j P^-1 EthetaSq) + tr(P^-1 P_j)
    
%     grad = tr_j - tr_inv_j; % dF/d alpha_j = Tr( R_j EthetaSq ) - Tr(R(alpha)^-1 R_j)
    
    
   
    if nargout>2
        hess = squeeze(sum(sum(bsxfun(@times, PinvP_j, ...
            permute(2*PinvP_jPinvEthetaSq - PinvP_j, [2 1 4 3])), 1), 2));
%         hess = squeeze(sum(sum(bsxfun(@times, PinvP_j, ...
%             permute(2*PinvP_jPinvEthetaSq, [2 1 4 3])), 1), 2));
%         traceIndex2 = bsxfun(@plus, 1:(n+1):(n^2), (0:nKers^2-1)'*n^2); 
%         PinvP_iPinvP_j = mtimes3(permute(PinvP_j, [1 2 4 3]), PinvP_j); 
%         traceThingy2 = mtimes3(PinvP_iPinvP_j,(2*PinvEthetaSq - eye(size(PinvEthetaSq)))); 
%         hess = sum(traceThingy2(traceIndex2), 2); 
%         hess = reshape(hess, nKers, nKers);
        hess = 0.5*(hess+hess'); 
        % d^2 F/d alpha_j d alpha_i = Tr(R(alpha)^-1 R_j R(alpha)^-1 R_i )
    end
    
end

end

function [val, grad, hess] = alphaTargetMultiInv(multiKernels,multiKernelChols,EthetaSq, alpha,n)
nKers = size(multiKernels,3); 

REthetaSq = mtimes3(multiKernels, EthetaSq); % R_j EthetaSq
C = triu(qr(reshape(permute(bsxfun(@times, reshape(sqrt(alpha),[1 1 nKers]), multiKernelChols), [2 1 3]), [n n*nKers])')); 
C=C(1:n, 1:n); 

traceIndex = bsxfun(@plus, 1:(n+1):(n^2), (0:nKers-1)'*n^2); 
% compute 
tr_j = sum(REthetaSq(traceIndex), 2); % Tr[R_j EthetaSq]

val = alpha*tr_j - sum(log(abs(diag(C))))*2; % F(alpha) = Tr[R(alpha) EthetaSq - log det R(alpha)

if nargout>1
    L = inv(C); % triangular, this is kinda ok
    RinvR_j = mtimes3(L*L', multiKernels); % R(alpha)^-1 R_j
    
    tr_inv_j = sum(RinvR_j(traceIndex), 2); %  Tr(R(alpha)^-1 R_j)
    
    grad = tr_j - tr_inv_j; % dF/d alpha_j = Tr( R_j EthetaSq ) - Tr(R(alpha)^-1 R_j)
    
    
   
    if nargout>2
        hess = squeeze(sum(sum(bsxfun(@times, RinvR_j, permute(RinvR_j, [2 1 4 3])), 1), 2)); 
        % d^2 F/d alpha_j d alpha_i = Tr(R(alpha)^-1 R_j R(alpha)^-1 R_i )
    end
    
end

end

function C = multiKerHelper(alpha, n, multiKernelChols)
nKers =size(multiKernelChols,3); 
C = reshape(permute(bsxfun(@times, reshape(sqrt(alpha),[1 1 nKers]), multiKernelChols), [2 1 3]), [n n*nKers])'; 
C = triu(qr(C));% qr correction
C = C(1:n, 1:n); % remove zeros which are unnecessary 
end


