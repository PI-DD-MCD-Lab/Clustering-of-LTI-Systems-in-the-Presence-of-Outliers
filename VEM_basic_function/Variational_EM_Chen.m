function [param_k] = Variational_EM_Chen(Phi,y)
% clc,clear
 
overshootOptim = @(iter).0;  
% 
% addpath outlier_robust_sysid_toolbox
% 
% % define default variational parameters

iterMax = 5000; 
iterMin = 100; 
iterVarMax = 1; 
iterProposal = 5; 
 
 
N = size(y,1);
tol = 1e-5; 
 
kerName = 'DC';
 
% 
% %noiseType = 'b';  
% 
 noiseType = 't'; 
 
% compute initialization guess with simple robust regression 
addpath outlier_robust_sysid_toolbox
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

 

end