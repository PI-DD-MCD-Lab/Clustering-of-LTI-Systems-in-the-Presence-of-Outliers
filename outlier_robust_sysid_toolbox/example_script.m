clc
clear all;close all;randn('state',1)

warning off all

% Simulation parameters (as used in one of the experiments in the paper)

N = 200;            % Data size
n = 100;            % Impulse response size
SNR = 100;           % Nominal ratio between noiseless output variance and noise variance
var_outlier = 10000;  % variance of an outlier (* nominal noise variance)
prob_outlier = 0.10; % probability of a sample to be an outlier
trials = 2;         % number of Monte Carlo simulations

pars.Ts = 1; 
pars.N = N; 
pars.na = 0; 
pars.nb = n; 
pars.doPlot = false; 
pars.iterMax = 500; 
pars.tol = 1e-6;
pars.iterMin = 50; 


for jj=1:trials
    [jj trials]
    
    tic
    
    % Generate input and its Toeplitz matrix
    
    band = [0 1];
    u = idinput(N,'RGS',band);
    U = T(u,N,n);

    % System generator (discard systems with "high" l2 gain)
    
    flag = 1;
    while flag
        g = gen_rand_sys(n,10,30,30);
        if norm(g) < 5
            flag = 0;
        end
    end
    
    % Output generation according to the model

    y = gen_output(g,U,SNR,prob_outlier,var_outlier);

        
    %% Identification

    %% Standard regularized identification (Gaussian noise assumption)
    
    % Noise variance and least-squares identification
    
    g_ls = U\y;
    sigma_ls = (norm(y-U*g_ls)^2)/(N-n);  % Note: sigma_ls = \sigma^2plot(L1
    
    % Build structure for TC (or SS) kernel, with no exponential decay for
    % the moment
    
    TC = ones(n,1)*[1:n];
    TC = max(TC,TC');

    
    hp = fmincon(@(x)marg_lik(x,y,U,TC,sigma_ls),[1 .5],[],[],[],[],[0 0],[10^6 1]); % Hyperparameter estimation via marginal likelihood maximization

    K = hp(2).^TC; % Scaled kernel
    g_gaussian = hp(1)*K*U'*inv(hp(1)*U*K*U' + sigma_ls*eye(N))*y; % estimated impulse response
    
       
   %% Robust methods identification
    
     
   %% Student's t density
   %%%%%%%%%%%%%%%%%%%%%%
      
   g_student = reg_sysid_student_better_init(y,u,n);
     
   %% Laplacian density
   %%%%%%%%%%%%%%%%%%%%
   
   g_laplace = reg_sysid_laplace(y,u,n);
   
   
   %%
%    
%    param_zork = varfir2(y,u, [], pars); 
%    g_mine = param_zork.theta.mu; 
%    
   %% Check results
   %%%%%%%%%%%%%%%%
   
   % Collect the MSE of each method
   
   MSE_gaussian(jj) = norm(g - g_gaussian)/norm(g);             
   MSE_student(jj) = norm(g - g_student)/norm(g);
   MSE_laplace(jj) = norm(g - g_laplace)/norm(g);
%    MSE_mine(jj) = norm(g - g_mine)/norm(g);
  
  
end
%%
% Optional: visualize the boxplots of the fits
figure(91); 
boxplot(100*[1-MSE_laplace'  1-MSE_student'   1-MSE_gaussian'])
title('Fit [%]');
ax = gca;
ax.XTick = [1 2 3 4];
ax.XTickLabel = {'Laplace','Variational Student''s t', 'EM Student''s t', 'Gaussian'};
