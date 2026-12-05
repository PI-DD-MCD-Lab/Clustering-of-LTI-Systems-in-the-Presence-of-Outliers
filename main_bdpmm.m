 
clc, clear 
 
rng('default'); 
warning('off') 
c = parcluster('local');
c.NumWorkers = 100; 
parpool(c.NumWorkers);
   
% --------------------------------------------
% load data
% -------------------------------------------- 
  
 

 
path = '/home/tangxiaoquan/DPSMRM';

addpath([path '/basis functions'])

% ---------------- case: n30_k12  ----------------
repnum = [2,2,2,2,2,2,2,2 ,2,2,2,8]; % The number systems of each cluster
load('databank_outlier_N30_repi100_snr110_size100_prob1_scale10.mat')
 



true_labels = [1,1 ,2,2, 3,3, 4,4, 5,5, 6,6, 7,7, 8,8, 9,9 ,10,10, 11,11, 12,12,12,12,12,12,12,12]';



 
 
% --------------------------------------------
% some settings
% --------------------------------------------

 
K_true = size(repnum,2); % The number of clusters 
N = sum(repnum); % The number of LTI systems

T = 100; % The number of data collected from each LTI system
T_1 = 100; % use of data

nk = 1; % input delay (in number of samples)
num_iters = 5000;   % The number of iterations 
mc =100;   % Monte carlo simulation 
kernel_class = {'DC'};
d = 40; % The order of FIR model
burn_in = 2000;
 
% reshape data    
Y_all_re = permute(reshape(Y_all,N*T,[],1),[1 3 2]); 
U_all_re = permute(reshape(U_all,N*T,[],1),[1 3 2]);   

 
 

 

% --------------------------------------------
% Monte Carlo Simulation
% --------------------------------------------
l_all_mc = {};
Theta_all_mc = {};
Sigma_all_mc = {};
Psi_all_mc = {};

parfor repmc = 1:mc   

        tic 
        % --------------------------------------------
        % extract repmc_th  data set
        % --------------------------------------------    
        Y = Y_all_re(:,:,repmc);
        U = U_all_re(:,:,repmc);
 
        % reshape data  
        T =100;
        data = permute(reshape(Y,T,[],1),[1 3 2]); 
        u_all = permute(reshape(U,T,[],1),[1 3 2]);    
        data = data(1:T_1,:,:);
        u_all = u_all(1:T_1,:,:);
 
        T=T_1; 

        % --------------------------------------------
        % Initialise Gamma_0 
        % --------------------------------------------

        a_c = 1;
        b_c = 1;
        a_sigma = 1;
        b_sigma = 1;
        a_alpha=1;
        b_alpha=1;
        %epsilon = 0.05;  
        epsilon = 0.05; 

        %M=5; 
        M=50;

        step_lambda = 0.02;
        step_rho = 0.02;

        % --------------------------------------------
        % initialise alpha
        % --------------------------------------------   
        alpha = gamrnd(a_alpha, 1/b_alpha);


        % --------------------------------------------
        % initialise pi 
        % --------------------------------------------
        % sample from GEM distribution 

        v = [];
        pi0 = [];
        total = 0;

        while 1
            v_k = betarnd(1,alpha);
            pi_k = v_k*(1-total);
            pi0 = [pi0;pi_k];
            total = total + pi_k;

            if 1-total< epsilon
                break
            end   
        end

        % make sure sum(pi0(1:N_pi+1))=1
        N_pi = size(pi0,1);
        pi0(N_pi+1) =  1-sum(pi0) ; 
        K_pi = N_pi+1;
        K = K_pi;

        % --------------------------------------------
        % initialise l_i, i=1,...,N.
        % --------------------------------------------    
        l = zeros(N,1);
        Ns = zeros(K,1); 
        for i=1:N 
           [~,select] = max( mnrnd(1,pi0) );  
           l(i) = select; 
           Ns(select) = Ns(select)+1;
        end

        % relabel l_i, 
        l_ini = l;
        for j=1:K_pi   
            if Ns(j)==0
               l(l_ini>=j) = l(l_ini>=j)-1;
               K = K-1;
            end
        end
        Ns = Ns(Ns~=0);

        %fprintf('Initial number of cluster: '), disp(K)
        %fprintf('Initial labels: '), disp(l')      


        % --------------------------------------------
        % initialise eta_k, theta_k, k=1,...,K.
        % --------------------------------------------
        Theta = zeros(d,K);
        Psi = {}; 

        for k=1:K

            Ps = zeros(d,d); 
            switch kernel_class{1}          
                case 'DC' 
                     scale_c = 1/gamrnd(a_c,1/b_c); 
                     lambda = rand;
                     rho = -1+2*rand;
                     hyper = [lambda, rho, log(scale_c)];
                     for dk = 1:d
                         for dj = 1:d
                             Ps(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj)) ;
                         end
                     end

                case 'TC' 
                    scale_c = 1/gamrnd(a_c,1/b_c); 
                    lambda = rand;
                    hyper = [lambda, log(scale_c)];
                    t=abs(hyper(1)).^(1:d); %exp(-beta*[1:nb])
                    for dk=1:d
                        for dj=1:d
                            Ps(dk,dj) =min(t(dk),t(dj));
                        end
                    end         

                case 'SS' 
                    scale_c = 1/gamrnd(a_c,1/b_c); 
                    lambda = rand;
                    hyper = [lambda, log(scale_c)];
                    t=abs(hyper(1)).^(1:d);%exp(-beta*[1:nb])
                    for dk=1:d
                        for dj=1:d
                            Ps(dk,dj) = t(dk)*t(dj)*min(t(dk),t(dj))/2-min(t(dk),t(dj))^3/6;
                        end
                    end
            end     

            try 
                Ls = chol(Ps)'* sqrt(exp(hyper(end)));

            catch
                Ls = chol(Ps + 1e-4*eye(d))'* sqrt(exp(hyper(end)));

            end         

            Psi(:,:,k) = {hyper};
            theta_k = Ls * mvnrnd(zeros(d,1),eye(d))';
            Theta(:, k) = theta_k;             

        end

        % --------------------------------------------
        % initialise sigma_i^2, i=1,...,N. 
        % --------------------------------------------  

        Sigma = zeros(N,1);
        for i=1:N  
            Sigma(i) = 1/gamrnd(a_sigma,1/b_sigma);           
        end   

        % -------------------------------------------- 
        % Bayesian inference for DPLRMM
        % --------------------------------------------

        %[l_all_it,Theta_all_it,Sigma_all_it,Psi_all_it] = Bayesian_Inference_bdpmm(data,u_all,kernel_class, d, N,T,num_iters, nk, Ns, K, alpha, l, Psi, Theta, Sigma, a_sigma, b_sigma, a_c,b_c, a_alpha, b_alpha, M,step_lambda,step_rho);    
        %[params] = Bayesian_Inference_bdpmm(data,u_all,kernel_class, d, N,T,num_iters, nk, Ns, K, alpha, l, Psi, Theta, Sigma, a_sigma, b_sigma, a_c,b_c, a_alpha, b_alpha, M,step_lambda,step_rho,burn_in);    
       [paramsalpha, paramsl, paramsTheta, paramsSigma, paramsPsi] = Bayesian_Inference_bdpmm(data,u_all,kernel_class, d, N,T,num_iters, nk, Ns, K, alpha, l, Psi, Theta, Sigma, a_sigma, b_sigma, a_c,b_c, a_alpha, b_alpha, M,step_lambda,step_rho,burn_in);    

            [para_temp] = bdpmm_summary_final(true_labels,N,K,d,zeros(d,1),paramsl,zeros(d,1),1,burn_in)
            %paramsl_mc(rep).paramsl = paramsl;
            params_mc(repmc).para_temp = para_temp;


        %l_all_mc = [l_all_mc {l_all_it}];
        
        %Theta_all_mc = [Theta_all_mc {Theta_all_it}];
        %Sigma_all_mc = [Sigma_all_mc {Sigma_all_it}];
        %Psi_all_mc = [Psi_all_mc {Psi_all_it}];
        elapsedTime{repmc} = toc;
      
end

% ---------------- case: n30_k12  ----------------

 
save('params_bdpmm_mc_100_dc_5000it_snr110_n30_100t_prob001_scale10_final', 'params_mc', 'elapsedTime')
 

delete(gcp('nocreate'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
