%% --------------------------------------------
%  Variational Inference Method
%% --------------------------------------------
 
clc,clear
rng('default')
%rng(1000)

%warning('off') 

% --------------------------------------------
% load data
% --------------------------------------------
path = '/home/tangxiaoquan/DPSMRM';

addpath([path '/basis functions'])

load('databank_outlier_N30_repi100_snr110_size100_prob1_scale10.mat')

T=100;

% --------------------------------------------
% the number of subsystems
  
N = 30;  
% --------------------------------------------
% the number of data collected from each LTI system
T_1 = 100;  
% --------------------------------------------
% the order of FIR model
d = 40;
% --------------------------------------------
% input delay (in number of samples)
nk = 1; 

% --------------------------------------------
% provide candidate kernels
% --------------------------------------------
kernel_class = {'DC'};
%kc_num = size(kernel_class,2);

% --------------------------------------------
% the number of workers  
% --------------------------------------------   
% {
c = parcluster('local');
c.NumWorkers = 100;%85%70
parpool(c.NumWorkers);
%}
 

%% --------------------------------------------
%  Monte Carlo Simulation
%% --------------------------------------------

maxiter = 5000;  % max iterations for vi

mcs = 100;  % number of monte carlo runs
 
% --------------------------------------------
% reshape data   
% --------------------------------------------
Y_all_re = permute(reshape(Y_all,N*T,[],1),[1 3 2]); 
U_all_re = permute(reshape(U_all,N*T,[],1),[1 3 2]);    
params_mc = {};
params_all = {};
 
 
parfor repmc = 1:mcs
%for repmc = 1 
	tic
    % --------------------------------------------
    % extract data: repmc_th iteration 
    % --------------------------------------------    
    Y = Y_all_re(:,:,repmc);
    U = U_all_re(:,:,repmc);
  
    % -------------------------------------------
    % reshape data  N systems   
    % --------------------------------------------
    T =100;
    data = permute(reshape(Y,T,[],1),[1 3 2]); 
    u_all = permute(reshape(U,T,[],1),[1 3 2]);    
    data = data(1:T_1,:,:);
    u_all = u_all(1:T_1,:,:);
    T=T_1;

    phi_i_cell = {};
    data_i_cell = {};

   
    % ---------------------------------------------------
    % initialization: v, c, Theta, Z and alpha eta eta_z
    % ---------------------------------------------------
 
    %[params] = vi_dpm_blrngm_init(data, u_all, N, T, d,nk,kernel_class);
    [params, phi_i_cell, data_i_cell] = vi_dpm_blrngm_init_0(data, u_all, N, T, d,nk,kernel_class);
    iter = 1;
    [params] = vi_dpm_blrngm_ELBO(params, N, T, d, iter);
    disp(params(iter).ELBO)  
    disp(iter) 
    disp(params(iter).c')     
    % ---------------------------------------------------
    % Varitional EM : v, c, Theta, Z and alpha eta eta_z
    % ---------------------------------------------------    
    iter = 2;
    while iter <= maxiter 

 
 
        [params,flag_exp] = vi_dpm_blrngm_expectation_v1(data_i_cell, phi_i_cell, N, T, d, nk, params,iter,kernel_class);
 
 
        [ params ]  = vi_dpm_blrngm_maximize_v1(data_i_cell, phi_i_cell, N, T, d,nk, params, iter,kernel_class);

        [params] = vi_dpm_blrngm_ELBO_v1(params, N, T, d, iter,maxiter,flag_exp);
        %if abs( (params(iter).ELBO-params(iter-1).ELBO))/(1+abs(params(iter-1).ELBO )) < 1e-7 && abs( (params(iter).ELBO-params(iter-1).ELBO))/(1+abs(params(iter-1).ELBO ))>0 %|| abs( (params(iter).ELBO-params(iter-1).ELBO))/(1+abs(params(iter-1).ELBO ))==0 && flag_exp ==0 
        
        if abs( (params(iter).ELBO-params(iter-1).ELBO))/(1+abs(params(iter-1).ELBO )) < 1e-8 && abs( (params(iter).ELBO-params(iter-1).ELBO))/(1+abs(params(iter-1).ELBO ))>0 %|| abs( (params(iter).ELBO-params(iter-1).ELBO))/(1+abs(params(iter-1).ELBO ))==0 && flag_exp ==0 
            fprintf('Algorithm converged at iteration:\n')
            %disp(iter-1)
            break
        end
        
         disp(params(iter).ELBO)  
         disp(iter) 
         disp(params(iter).c') 
        
        if iter == maxiter
            fprintf('Algorithm ended with ELBO:\n')
            disp(params(iter).ELBO)            
        end
        iter = iter + 1;
    end 
    params_mc = [params_mc  {params(end)} ];
    elapsedTime{repmc} = toc;    
    elbo_mc{repmc} = [params.ELBO];   
end

 
save('params_mc_100_dc_5000it_snr110_n30_100t_prob001_scale10_final_new', 'params_mc', 'elapsedTime', 'elbo_mc')
 
delete(gcp('nocreate'))
