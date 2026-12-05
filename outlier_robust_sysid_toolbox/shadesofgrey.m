% clc
% clear all;close all;
% randn('state',1)
rng('default'); 
warning off all

% Simulation parameters (as used in one of the experiments in the paper)

N = 200;            % Data size
n = 100;            % Impulse response size
SNR = 10;           % Nominal ratio between noiseless output variance and noise varianc
trials = 50; 


% idgreyFun = @motorDynamics;
% aux = 1; 
% idpar0 = 10; 
% idparGuess = .7; 
% idparLower = 0;
% idparUpper = 50; 
idgreyFun = @testgrey;
aux = []; 
idpar0 = [.9 .7 3]; 
idparGuess = [.6 .8 5]; 
idparLower = [-.99 -.99 -inf];
idparUpper = [.99 .99 inf]; 
for jj=1:trials
    [jj trials]
    
    tic
    
    % Generate input and its Toeplitz matrix
    
    band = [0 1];
    u = idinput(N,'RGS',band);
    U = T(u,N,n);
    
    g_idgrey_true = idgrey2fir(n, idgreyFun, idpar0, 1, aux);
    g0=g_idgrey_true; 
    g0(15:n)=g_idgrey_true(15:n)-exp(10\(-15:-1:-n)')*5; 
    
%     Output generation according to the model

    y = gen_output(g0,U,SNR,0,0);

        
    %% Identification
    
    % Noise variance and least-squares identification
    
    g_ls = U\y;
    sigma_ls = (norm(y-U*g_ls)^2)/(N-n);  % Note: sigma_ls = \sigma^2plot(L1
    
    % Build structure for TC (or SS) kernel, with no exponential decay for
    % the moment
    
    TC = ones(n,1)*[1:n];
    TC = max(TC,TC');
    TC = inf*ones(n,n);
    TC(1:n+1:end) = 0:n-1; 

    
    hp = fmincon(@(x)marg_lik_idgrey(x,y,U,TC,sigma_ls, idgreyFun, aux) - 0*log(x(1)),[1 .5 idparGuess],[],[],[],[],[.1 .3 idparLower],[10^4 .99 idparUpper]); % Hyperparameter estimation via marginal likelihood maximization
    
    K = hp(2).^TC; % Scaled kernel
    ghat = idgrey2fir(n, idgreyFun, hp(3:end), 1, aux);
    g_shades = ghat + hp(1)*K*U'*inv(hp(1)*U*K*U' + sigma_ls*eye(N))*(y-U*ghat); % estimated impulse response
    [idpar0; idparGuess; hp(3:end)] 
    
    hp(1:2)
    
    g_ls = U\y;
    sigma_ls = (norm(y-U*g_ls)^2)/(N-n);  % Note: sigma_ls = \sigma^2plot(L1
    
    % Build structure for TC (or SS) kernel, with no exponential decay for
    % the moment
    
    TC = ones(n,1)*[1:n];
    TC = max(TC,TC');
    
    hp = fmincon(@(x)marg_lik(x,y,U,TC,sigma_ls),[1 .5],[],[],[],[],[0 0],[10^6 1]); % Hyperparameter estimation via marginal likelihood maximization

    K = hp(2).^TC; % Scaled kernel
    g_gaussian = hp(1)*K*U'*inv(hp(1)*U*K*U' + sigma_ls*eye(N))*y; % estimated impulse response
    
    hp(1:2)
       
   d = iddata(y, u, 1); 
   init_sys = idgrey(idgreyFun, idparGuess, 'd', aux, 1); 
   
   sys = greyest(d, init_sys); 
   gidgrey = impulse(sys, 0:n-1); 
   
   
   
   % Collect the MSE of each method
   
   MSE_shades(jj) = norm(g0 - g_shades)/norm(g0);
   MSE_gaussian(jj) = norm(g0 - g_gaussian)/norm(g0);  
   MSE_idgrey(jj) = norm(g0 - gidgrey)/norm(g0);          
% figure, plot([g_idgrey_true g0 g_shades g_gaussian gidgrey g_shades-ghat])
% legend('original', 'true (perturbed)', 'shades', 'gauss', 'idgrey', 'diff')
  
  
end
%%
figure
boxplot(100*(1-[MSE_shades; MSE_gaussian; MSE_idgrey]'))

ax = gca;
ax.XTick = [1 2 3];
ax.XTickLabel = {'Shades','Standard regularization', 'idgrey'};