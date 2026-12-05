
clc,clear
rng('default')
warning('off')

% {
c = parcluster('local');
c.NumWorkers = 100;%85%70
parpool(c.NumWorkers);
%}

path = '/home/tangxiaoquan/DPSMRM';

addpath([path '/basis functions'])

% ---------------- case: n30_k12  ----------------
load('databank_outlier_N30_repi100_snr110_size100_prob1_scale10.mat')

N=30;
 
K_true = 12; 

labels_true = [1,1,  2,2, 3,3, 4,4, 5,5, 6,6, 7,7, 8,8, 9,9, 10,10, 11,11, 12,12, 12,12, 12,12, 12,12]'; 

     
d=40;
mc=100;
T = 100;
T_1 = 100;

% --------------------------------------------
% reshape data   
% --------------------------------------------
Y_all_re = permute(reshape(Y_all,N*T,[],1),[1 3 2]); 
U_all_re = permute(reshape(U_all,N*T,[],1),[1 3 2]);   


l_all_Rob = {}; 
l_all_VEM = {}; 

parfor repmc=1:mc
%for repmc=1 
    tic
    % --------------------------------------------
    % extract data: repmc_th iteration 
    % --------------------------------------------    
    Y = Y_all_re(:,:,repmc);
    U = U_all_re(:,:,repmc);     

    T=100;
    data = permute(reshape(Y,T,[],1),[1 3 2]); 
    u_all = permute(reshape(U,T,[],1),[1 3 2]); 
    data = data(1:T_1,:,:);
    u_all =  u_all(1:T_1,:,:); 
 
    
    Theta_Rob = [];
    Theta_VEM = [];
    Sigma = [];

    
    for i = 1:N

        id_data = iddata(data(:,:,i),u_all(:,:,i));
        
        [Phi_i, Y_i] = data_reshape(id_data,d,1,1);

        
        [param] = Variational_EM_Chen(Phi_i,Y_i);         
        
        Theta_VEM = [Theta_VEM param.theta.mu];
         
      
    end 
    
    %% VEM(Chen) + clustering

    label_VEM_kmeans = kmeans(Theta_VEM',12);
	[~, ~, label_VEM_kmeans] = unique(label_VEM_kmeans, 'stable');
    AMI_VEM(repmc) = AMI(labels_true,label_VEM_kmeans);  
    K_VEM(repmc) = max(label_VEM_kmeans);
    
 
    l_all_VEM{repmc} =  label_VEM_kmeans; 
    elapsedTime{repmc} = toc;
end
      
params.K_VEM = K_VEM;
params.l_all_VEM = l_all_VEM;
params.AMI_VEM = AMI_VEM; 

 
% ---------------- case: n30_k12  ----------------


save('params_kmeans_n30_k12_snr110_prob001_scale_10_truek','params', 'elapsedTime')
 
 

delete(gcp('nocreate'))
  
disp('finish')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
