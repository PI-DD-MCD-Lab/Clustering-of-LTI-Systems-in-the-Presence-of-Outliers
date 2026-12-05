function [params, phi_i_cell, data_i_cell] = vi_dpm_blrngm_init_0(data, u_all, N, T, d,nk, kernel_class)
% data: all output data, e.g., Y.
% u_all: all input data, e.g., Phi.
warning('off')
%[N_T, ~] = size(data);

 
% --------------------------------------------
% initialise q(alpha)^0
% --------------------------------------------
a = 1;
b = 1;

params.alpha.a = a;
params.alpha.b = b;

params.alpha.a_alpha = a;
params.alpha.b_alpha = b;

% --------------------------------------------
% initialise K_T 
% --------------------------------------------
%sample from stick_breaking distribution
%%{ 
epsilon = 0.05; % tolerance for stick_breaking
alpha0 = gamrnd(a,b);

%%
%[pi0, v] = stick_breaking(alpha0, epsilon); 

v(1) = betarnd(1,alpha0);
pi0(1) = v(1); 
%%

% make sure sum(pi0(1:K_T))=1
N_pi = size(pi0,1);
K_T = N_pi+1;
pi0(K_T) =  1-sum(pi0) ; 
v(K_T) = 1 ; 


% --------------------------------------------
% initialise label c_i^0 and q(c_i)^0, i=1,..,N.
% --------------------------------------------   
%{
c = zeros(N,1);
Ns = zeros(K_T,1); 

for i=1:N
    %[~,select] = max( mnrnd(1,ones(1,K_T)/K_T) ); 
   [~,select] = max( mnrnd(1,pi0) );  
   c(i) = select; 
   Ns(select) = Ns(select)+1;
   %c_p_cell(i) = {pi0};
   %c_p_cell(i) = {ones(1,K_T)/K_T};
end

% -------------------------------------------- 
% some clusters do not have any system
z_pre = 1*c;
K_pre = 1*K_T;
Ns_pre = 1*Ns;
%pi0_pre = pi0;
v_pre = 1*v;
j=1;
while size(Ns_pre,1)> size(Ns_pre(Ns_pre~=0),1)
    if Ns_pre(j)==0
       
       z_pre(z_pre>=j) = z_pre(z_pre>=j)-1;
       K_pre = K_pre-1;      
       Ns_pre = Ns_pre( linspace(1,K_pre+1,K_pre+1)~= j);
       v_pre = v_pre( linspace(1,K_pre+1,K_pre+1)~= j);
       %pi0_pre = pi0_pre( linspace(1,K_pre+1,K_pre+1)~= j);
       %j=j;
    else
        j=j+1;
    end
    v_pre(end) = 1;

end

K_T = K_pre;


params.c = z_pre;
%params.c.p_ik_vec = pi0;
params.K_T = K_T;
K_T_all= K_T;
params.K_T_all = K_T_all;

for i=1:N
    p_temp = zeros(1,K_T);
    p_temp(z_pre(i)) = 1;
%     p_temp = ones(1,K_T)/K_T;
    c_p_cell(i) = {p_temp};
end
params.c_p_cell = c_p_cell;
%}

c = zeros(N,1); 

for i=1:N 
   [~,select] = max( mnrnd(1,pi0) );  
   c(i) = select;  
end

params.c = c; 
params.K_T = K_T;
K_T_all= K_T;
params.K_T_all = K_T_all;

for i=1:N
    p_temp = zeros(1,K_T);
    %p_temp(z_pre(i)) = 1;
    p_temp(c(i)) = 1;
%     p_temp = ones(1,K_T)/K_T;
    c_p_cell(i) = {p_temp};
end
params.c_p_cell = c_p_cell;

% --------------------------------------------
% initialise q(v_k)^0, k=1,..,K.
% -------------------------------------------- 
% ak_vec = zeros(K_T,1);
% bk_vec = zeros(K_T,1);
% for k=1:K_T
%     ak_vec(k) = 0;
%     bk_vec(k) = 0;
%     if k==K_T
%         for i=1:N
%             p_ik_vec = c_p_cell(i);
%             p_ik_vec = p_ik_vec{1};
%             ak_vec(k) = ak_vec(k) + p_ik_vec(k);
%             bk_vec(k) = bk_vec(k);
%         end        
%     else
%         for i=1:N
%             p_ik_vec = c_p_cell(i);
%             p_ik_vec = p_ik_vec{1};            
%             ak_vec(k) = ak_vec(k) + p_ik_vec(k);
%             bk_vec(k) = bk_vec(k) + sum(p_ik_vec(k+1:end));
%         end         
%     end
% end
ak_vec = zeros(K_T-1,1);
bk_vec = zeros(K_T-1,1);
for k=1:K_T-1

    for i=1:N
        p_ik_vec = c_p_cell(i);
        p_ik_vec = p_ik_vec{1};            
        ak_vec(k) = ak_vec(k) + p_ik_vec(k);
        bk_vec(k) = bk_vec(k) + sum(p_ik_vec(k+1:end));
    end         

end

params.Beta.ak_vec = ak_vec;
params.Beta.bk_vec = bk_vec;

%{
% c=[1,1,1,2,2,2,3,3,3]';
% Ns=[3,3,3];
z_pre = 1*c;
K_pre = 1*K_T;
Ns_pre = 1*Ns;
pi0_pre = pi0;
j=1;
while size(Ns_pre,1)> size(Ns_pre(Ns_pre~=0),1)
    if Ns_pre(j)==0
       z_pre(z_pre>=j) = z_pre(z_pre>=j)-1;
       K_pre = K_pre-1;      
       Ns_pre = Ns_pre( linspace(1,K_pre+1,K_pre+1)~= j);
       pi0_pre = pi0_pre( linspace(1,K_pre+1,K_pre+1)~= j);
       %j=j;
    else
        j=j+1;
    end
 

end

% the number of distinct values of c
[~,~,l] = unique(c);
K = max(l);

params0.v = v;
params0.c = c;
params0.K = K;
params0.Ns = Ns;
params0.K_T = K_T;
%}
% ------------------------------------------
% initialise Psi,nu,R with assumption
% --------------------------------------------


nu = 2;%10; % degree of freedom of student's t distribution
R = 1; % scale of variance
params.nu = nu;
params.R = R;

%R = max(S_R/(N*(T-d)), tol);
params.S_R = R*(N*(T-d));



L = zeros(K_T*d,d);
L = permute(reshape(L, d, K_T, d),[1 3 2]);
mu = zeros(d,K_T);
Sigma = zeros(K_T*d,d);
Sigma = permute(reshape(Sigma, d, K_T, d),[1 3 2]);

z_pre = c;

for i=1:N
    
    % give data
    data_i = data(:,:,i);  
    phi_i = u_all(:,:,i);  
    id_data_i = iddata(data_i,phi_i);
    [phi_i,data_i] = data_reshape(id_data_i,d,nk,1); 
    phi_i_cell(:,:,i) = {phi_i};
    data_i_cell(:,:,i) = {data_i};

end

for k=1:K_T 
    if any(z_pre==k)
        %tic
        % --------------------------------------------
        % extract kth input/output
        % --------------------------------------------
        z = z_pre;
        ini_datak = data(:,:,z == k);  % output of cluster k
        ini_uk = u_all(:,:,z == k);  % input of cluster k 
        zk_equ = size(z(z == k),1);
        % --------------------------------------------
        % reshape kth input/output
        % --------------------------------------------  
        id_data = [];  
        for itp=1:zk_equ
            if itp==1
                id_data =  iddata(ini_datak(:,:,itp),ini_uk(:,:,itp));
            else
                id_data = [id_data; iddata(ini_datak(:,:,itp),ini_uk(:,:,itp))];
            end
        end     

        [phik, datak] = data_reshape(id_data,d,nk,zk_equ);
        % --------------------------------------------
        %  initialise D_k
        % --------------------------------------------
        % % initialise D_k with initial guess of theta given by robust regression
        %[thRobk, ~] = robustfit(phik, datak, 'cauchy', 2.4, 0); 
        %[D_k, E_zk] = compute_eq_zk(params0, datak, phik, thRobk, T, kernel_selected_all(k), 1);

        % initialise D_k with initial guess of theta with kernel_class{1}=
        % DC assuming that D_k is identity matrix.
        D_k = 1*eye(size(phik,1));
        % {
        [theta, ~, ~, ~, ~, Cov_k,~,~] = rfir_modified(kernel_class{1},id_data,d,{eye(size(D_k,1))/D_k},zk_equ);  
        %params0.kernel_ini(1).eta = estinfo.Hyperparameter;
        E_zi_all_k = [];
        %index = find(z==k);
        for numi = 1:zk_equ
            for numj=1: (T-d)
               %alpha = (params0.eta_z+1)/2;
               alpha = (params.nu+1)/2;
               %alpha_it_mat(index(numi),numj) = alpha;
               eq_residual_ij = phik((numi-1)*(T-d)+numj,:)* Cov_k*phik((numi-1)*(T-d)+numj,:)' + (datak((numi-1)*(T-d)+numj,:)-phik((numi-1)*(T-d)+numj,:)*theta)^2;
               %beta = params0.eta_z/2 + 1/(2*params0.R)*eq_residual_ij;
               beta = params.nu/2 + 1/(2*params.R)*eq_residual_ij;
               %beta_it_mat(index(numi),numj) = beta;
               E_zi_all_k = [E_zi_all_k, alpha/beta]; 
               %E_zi_i = [E_zi_i, alpha/beta];
            end  

        end
        D_k = diag(E_zi_all_k/params.R); 

        % --------------------------------------------
        % initialise eta_k
        % --------------------------------------------       
        [theta, estinfo, ~, ~, ~, Cov, P_chol, ~] = rfir_modified(kernel_class{1},id_data,d,{eye(size(D_k,1))/D_k},zk_equ); 
        L(:,:,k) = P_chol;
        Psi(k) = {estinfo.Hyperparameter};

        % --------------------------------------------
        % initialise q(theta_k)^0
        % --------------------------------------------  

        mu(:,k) = theta;
        Sigma(:,:,k) = Cov;


    % }
    else
        num_rand = randperm(N);
        num_2 = 3; 
        index1 = num_rand(1:num_2);
        
        %z = z_pre;
        ini_datak = data(:,:, index1);  % output of cluster k
        ini_uk = u_all(:,:,index1);  % input of cluster k 
        zk_equ = max(size(index1));
        % --------------------------------------------
        % reshape kth input/output
        % --------------------------------------------  
        id_data = [];  
        for itp=1:zk_equ
            if itp==1
                id_data =  iddata(ini_datak(:,:,itp),ini_uk(:,:,itp));
            else
                id_data = [id_data; iddata(ini_datak(:,:,itp),ini_uk(:,:,itp))];
            end
        end     

        [phik, datak] = data_reshape(id_data,d,nk,zk_equ);
        % --------------------------------------------
        %  initialise D_k
        % --------------------------------------------
        % % initialise D_k with initial guess of theta given by robust regression
        %[thRobk, ~] = robustfit(phik, datak, 'cauchy', 2.4, 0); 
        %[D_k, E_zk] = compute_eq_zk(params0, datak, phik, thRobk, T, kernel_selected_all(k), 1);

        % initialise D_k with initial guess of theta with kernel_class{1}=
        % DC assuming that D_k is identity matrix.
        D_k = 1*eye(size(phik,1));
        % {
        [theta, ~, ~, ~, ~, Cov_k,~,~] = rfir_modified(kernel_class{1},id_data,d,{eye(size(D_k,1))/D_k},zk_equ);  
        %params0.kernel_ini(1).eta = estinfo.Hyperparameter;
        E_zi_all_k = [];
        %index = find(z==k);
        for numi = 1:zk_equ
            for numj=1: (T-d)
               %alpha = (params0.eta_z+1)/2;
               alpha = (params.nu+1)/2;
               %alpha_it_mat(index(numi),numj) = alpha;
               eq_residual_ij = phik((numi-1)*(T-d)+numj,:)* Cov_k*phik((numi-1)*(T-d)+numj,:)' + (datak((numi-1)*(T-d)+numj,:)-phik((numi-1)*(T-d)+numj,:)*theta)^2;
               %beta = params0.eta_z/2 + 1/(2*params0.R)*eq_residual_ij;
               beta = params.nu/2 + 1/(2*params.R)*eq_residual_ij;
               %beta_it_mat(index(numi),numj) = beta;
               E_zi_all_k = [E_zi_all_k, alpha/beta]; 
               %E_zi_i = [E_zi_i, alpha/beta];
            end  

        end
        D_k = diag(E_zi_all_k/params.R); 
                [theta_new,estinfo, ~,~, P_new,Sigma_new,L_new, ~] = rfir_modified(kernel_class{1},id_data,d,{eye(size(D_k,1))/D_k},zk_equ); 
                eta_new = estinfo.Hyperparameter;  

                mu(:,k) = theta_new;%+L_new * mvnrnd(zeros(d,1),eye(d))'; %zeros(d,1);%theta_new+L_new * mvnrnd(zeros(d,1),eye(d))'; 
                Sigma(:,:,k) = Sigma_new; %L_new*L_new';
                L(:, :, k) = L_new; 
                Psi(k) = {eta_new};   
                
      
    end

    
end

params.L = L;
params.Psi = Psi;

params.Theta.mu = mu;
params.Theta.Sigma = Sigma;

% --------------------------------------------
% initialise q(z_it)^0, i=1,..,N, t=1,...,T-d
% -------------------------------------------- 
alpha_it_mat = zeros(N,T-d);
beta_it_mat = zeros(N,T-d);
for i=1:N
    k = params.c(i); 
    ini_datak = data(:,:,i);  % output of cluster k
    ini_uk = u_all(:,:,i);  % input of cluster k          
    id_data =  iddata(ini_datak,ini_uk);
    zk_equ = 1;
    [phik, datak] = data_reshape(id_data,d,nk,zk_equ);     
    
    for j=1: (T-d) 
       alpha = (params.nu+1)/2; 
       eq_residual_ij = phik(j,:)*params.Theta.Sigma(:,:,k)*phik(j,:)' + (datak(j,:)-phik(j,:)*params.Theta.mu(:,k))^2;
       beta = params.nu/2 + 1/(2*params.R)*eq_residual_ij;
       %Z(1,(i-1)*(T-d)+j) = gamrnd(alpha, beta);
       %eq_residual_mat(i,j) = eq_residual_ij;
       %eq_log_Z_mat(i,j) = psi(alpha)-log(beta);
       %E_zi_all(j,i) = alpha/beta;
       %E_zi_all(i,j) = alpha/beta;
       alpha_it_mat(i,j) = alpha;
       beta_it_mat(i,j) = beta;
    end
 
end
params.z_it.alpha_it_mat = alpha_it_mat;
params.z_it.beta_it_mat = beta_it_mat;

