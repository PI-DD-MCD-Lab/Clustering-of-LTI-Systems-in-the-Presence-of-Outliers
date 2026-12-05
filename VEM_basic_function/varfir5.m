function [param_k, hyper_k, mdls, descs, lambda] = varfir5(y,u,pars)
figDelta = 0;  %#ok<NASGU>
clearFigs = 1;  %#ok<NASGU>
doPlot = true; 
overshootOptim = @(iter).0;  

addpath outlier_robust_sysid_toolbox

% define default variational parameters
%iterMax = 5000; 
%iterMin = 100; 
iterMax = 50; 
iterMin = 10; 
iterVarMax = 1; 
iterProposal = 5; 
initThetaMu = [];
initThetaCov = [];
initSigma2 = []; 

% generate data
N = 150;
tDOF = 1; 
noiseScale = .1; 

tol = 1e-5; 

m0 = []; 
Ts = 1; 
% ARX parameters
na = 0; 
nb = 50; 
nk = 0; 



nKers = 20; 
% kerName = 'multi'; 
% kerName = 'multiinv'; 
 kerName = 'DC';
%kerName = 'TC'; 

numPSISsamples = 10000; 

%noiseType = 'b';  

 noiseType = 't'; 



if nargin >= 3 && isstruct(pars)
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
    y = lsim(tf(B0, A0, Ts), u) + lsim(tf(1, A0, Ts), e);
	m0 = idtf(B0, A0, 1);
    
%     m0 = tf(1,1); 
    load('water_tank_data_paper'); 
    y=y(501:end);
    u=u(501:end);
    N = length(y); 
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
    try
        tic
        [g_st, Pst, nuhat, sigma_ls, hp] = reg_sysid_student_better_init(y,u,nb); 
        toc
        m4 = idtf(g_st', [1 zeros(1,length(g_st)-2)], 1); 
        set(m4, 'userdata', {Pst, nuhat, sigma_ls, hp}); 
    catch
        m4 = idtf(); 
    end
else 
    m4 = idtf();
end

% compute initialization guess with simple robust regression 

[thRob, statsRobust] = robustfit(Phi, y, 'cauchy', 2.4, 0); 
sigma2Hat = statsRobust.mad_s^2; 
cholprecHat = triu(qr(statsRobust.R))/sqrt(sigma2Hat); 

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
                'alphaInit', combvec(-5:5:5, .55:.1:.95)', ...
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
                'a', 5/2, ...
                'b', 0.1, ...
                'alpha', [], ...
                'type', noiseType ...
                  ); 
              
hyper_0.kernel = ker; 




tic
nu_grid = [2; 4; 6];
sigma2_grid = sigma2Hat*[.01 .1 1 10]; 

for ii = 1:length(nu_grid)
    for jj = 1:size(hyper_0.kernel.alphaInit,1)
        for kk = 1:length(sigma2_grid)
        
        
            hypInit{ii,jj,kk} = hyper_0;  %#ok<AGROW>
            hypInit{ii,jj,kk}.nu = nu_grid(ii); %#ok<AGROW>
            hypInit{ii,jj,kk}.a = (nu_grid(ii))/2; %#ok<AGROW>
            hypInit{ii,jj,kk}.sigma2 = sigma2_grid(kk);  %#ok<AGROW>
            hypInit{ii,jj,kk}.alpha = hypInit{ii,jj,kk}.kernel.alphaInit(jj,:); %#ok<AGROW>
        
            EZinit = statsRobust.w; 
            
            if hypInit{ii,jj,kk}.type == 't'
                EZinit = (EZinit / mean(EZinit)); % typically EZ = 1 on average
                % Solve EZ = a/b where a = (hyper.nu + 1)/2 -> b = a/EZ
                Zinit = struct('a', (hypInit{ii,jj,kk}.nu + 1)/2, 'b', ((hypInit{ii,jj,kk}.nu + 1)/2)./EZinit, 'k', 0); 
            elseif hypInit{ii,jj,kk}.type == 'b' 
                EZinit = (EZinit / mean(EZinit)) * hypInit{ii,jj,kk}.a / (hypInit{ii,jj,kk}.a + hypInit{ii,jj,kk}.b); 
                % if possible, adjust so EZ is a/(a+b) on average
                EZinit = (EZinit / max(EZinit))*0.9; % but EZ < 1 so this is most important. 
                EZinit = max(EZinit, 0.01);  % lookup table implemented in 0.01 ... 0.9.
                
                % Solve EZ = (alpha./(alpha+beta)) .* hyp1f1g(alpha+1, alpha+beta+1, k) ./ hyp1f1g(alpha, alpha+beta, k) 
                % where alpha = hyper.a + 1/2, beta = hyper.b
                
                kinit = computeInverseEz(hypInit{ii,jj,kk}.a, hypInit{ii,jj,kk}.b, EZinit); 
                
                
                
                Zinit = struct('a', hypInit{ii,jj,kk}.a + 1/2, 'b', hypInit{ii,jj,kk}.b, 'k', kinit); 
                
                
            elseif hypInit{ii,jj,kk}.type == 'g'
                Zinit = struct('a', 1,'b',ones(N,1)); % doesn't matter, not used. 
            else 
                error('unknown noise model!'); 
            end
%             Zinit = struct('a', 2,'b',2*ones(N,1), 'k', 0); 
            
            param_0 = struct('theta', ...
                                struct('mu', thRob, ...
                                    'cholprec', cholprecHat,...
                                    'cholcov', inv(cholprecHat)), ...
                            'z', ...
                                Zinit); 


            param_0 = updateParamStatsTheta(param_0, y, Phi); 
            param_0 = updateParamStatsZ(param_0, hyper_0.type); 
            
            
            [elboInit(ii,jj,kk), paramTunedInit{ii,jj,kk}, hyperTunedInit{ii,jj,kk}] = ...
                run_variational(y, Phi, param_0, hypInit{ii,jj,kk}, iterProposal, iterProposal, 1, overshootOptim, tol, N);  %#ok<AGROW>
        end

    end
end

[~, init_ind] = max(elboInit(:));
param_0 = paramTunedInit{init_ind}; 
hyper_0 = hyperTunedInit{init_ind}; 


            
            
            
[elbo, param_k, hyper_k, iterMax, elbo_hist, param_hist, hyper_hist, lambda] = ...
    run_variational(y, Phi, param_0, hyper_0, iterMin, iterMax, iterVarMax, overshootOptim, tol, N);  %#ok<ASGLU>


k_PSIS = compute_k_PSIS(param_k, hyper_k, y, Phi, numPSISsamples);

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
elseif hyper_k.type == 'g'
    str = '                    sigma2         ';
    for ii = 1:size(ker.alphanames,1)
        str = [str '      ' ker.alphanames(ii,:)]; %#ok<AGROW>
    end

    disp(str); 
    fprintf('Initial hyper:')
    disp([hypInit{init_ind}.sigma2,  hypInit{init_ind}.alpha]);
    fprintf('Final hyper:  '); 
    disp([hyper_k.sigma2, hyper_k.alpha]);
    fprintf('\n'); 
else
    warning('unknown noise type!'); 
end


m3 = idpoly( [1 param_k.theta.mu(1:na)' zeros(1,nb+nk-1)],[zeros(1,nk), param_k.theta.mu(na+1:na+nb)'],[],[],[], hyper_k.sigma2*min(100, hyper_k.nu/max(hyper_k.nu-2,0)), Ts); 

if hyper_k.type == 't'
    set(m3, 'userdata', {'t', param_k.theta.cholprec, hyper_k.sigma2, hyper_k.alpha, hyper_k.nu, k_PSIS}); 
elseif hyper_k.type == 'b'
    set(m3, 'userdata', {'b', param_k.theta.cholprec, hyper_k.sigma2, hyper_k.alpha, [hyper_k.a, hyper_k.b], k_PSIS}); 
elseif hyper_k.type == 'g'
    set(m3, 'userdata', {'g', param_k.theta.cholprec, hyper_k.sigma2, hyper_k.alpha, [], k_PSIS}); 
else
    warning('unknown noise type!'); 
end

% set(m3, 'userdata', {param_k.theta.cholprec, hyper_k.nu, hyper_k.sigma2, hyper_k.alpha}); 

mdls = {m0, m1, m2, m3, m4};
descs = {'True', 'LS', 'Regul. LS', 'Regul. Student''s T', 'Regul Giulio'}; 


end

