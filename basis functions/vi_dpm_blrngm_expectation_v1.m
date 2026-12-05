function [params,flag_exp] = vi_dpm_blrngm_expectation_v1(data_i_cell, phi_i_cell,  N, T, d,nk, params,iter,kernel_class)

tol = sqrt(eps);

params(iter).alpha.a = params(iter-1).alpha.a;
params(iter).alpha.b = params(iter-1).alpha.b;

K_T = params(iter-1).K_T; % truncated dimension 

K_T_all = params(iter-1).K_T_all;
K_T_all(iter) = K_T;


% --------------------------------------------  
% updated alpha~G(a_alpha,b_alpha) at jth iteration
% --------------------------------------------

params(iter).alpha.a_alpha = params(iter-1).alpha.a + K_T-1;
eq_log_1_vk_sum = 0;
if K_T_all(iter-1)==K_T
    for k=1:K_T-1
        eq_log_1_vk = psi(params(iter-1).Beta.bk_vec(k) + params(iter-1).alpha.a_alpha/params(iter-1).alpha.b_alpha ) - ...
                      psi(params(iter-1).Beta.ak_vec(k) + params(iter-1).Beta.bk_vec(k) + params(iter-1).alpha.a_alpha/params(iter-1).alpha.b_alpha + 1);                               
        eq_log_1_vk_sum = eq_log_1_vk_sum + eq_log_1_vk;
    end
elseif K_T_all(iter-1)<K_T
    for k=1:K_T-1
        if k <= K_T_all(iter-1)-1
            %k=1,...,K_T_all(iter-1)-1
            eq_log_1_vk = psi(params(iter-1).Beta.bk_vec(k) + params(iter-1).alpha.a_alpha/params(iter-1).alpha.b_alpha ) - ...
                          psi(params(iter-1).Beta.ak_vec(k) + params(iter-1).Beta.bk_vec(k) + params(iter-1).alpha.a_alpha/params(iter-1).alpha.b_alpha + 1);                               
            eq_log_1_vk_sum = eq_log_1_vk_sum + eq_log_1_vk;
        else
            eq_log_1_vk = psi(params(iter-1).alpha.a_alpha/params(iter-1).alpha.b_alpha ) - ...
                          psi(params(iter-1).alpha.a_alpha/params(iter-1).alpha.b_alpha + 1);                               
            eq_log_1_vk_sum = eq_log_1_vk_sum + eq_log_1_vk;            
            
        end
    end    
    
end
params(iter).alpha.b_alpha = params(iter-1).alpha.b - eq_log_1_vk_sum;

 
% --------------------------------------------  
% updated vk~Beta(ak+1,bk+ eq_alpha), k=1,..,K.
% --------------------------------------------
 
ak_vec = zeros(K_T-1,1);
bk_vec = zeros(K_T-1,1);
for k=1:K_T-1

    for i=1:N
        p_ik_vec = params(iter-1).c_p_cell(i);
        p_ik_vec = p_ik_vec{1};   
        len = max(size(p_ik_vec)); 
        
        if K_T>len 
            p_ik_vec(len+1:K_T) = 0;
        end             
        ak_vec(k) = ak_vec(k) + p_ik_vec(k); 
        bk_vec(k) = bk_vec(k) + sum(p_ik_vec(k+1:K_T));
    end         

end

params(iter).Beta.ak_vec = ak_vec;
params(iter).Beta.bk_vec = bk_vec;



% --------------------------------------------  
% updated zi~Cat(p_{i,1},...,p_{i,K_T})
% --------------------------------------------
z = params(iter-1).c;

 
%phi_i_cell = {};
%data_i_cell = {};
num_a = 0;
flag_exp = 0;

for i=1:N
    
    % give data
    phi_i = phi_i_cell{:,:,i};
    data_i = data_i_cell{:,:,i};
       
    zi = z(i);
    hasMatch = any(z(linspace(1,N,N) ~= i) == zi);
    if hasMatch==0
        flag = 0;
        
        % regenerate eta theta for cluster zi.
%%
        	Ps_temp = zeros(d,d);  
        		
            switch kernel_class{1}          
                case 'DC' 
                    scale_c = 1/gamrnd(1,1/1); 
                    lambda = rand;
                    rho = -1+2*rand;
                    hyper = [lambda, rho, log(scale_c)];
                    for dk = 1:d
                        for dj = 1:d

                            Ps_temp(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj)) ;

                        end
                    end
                %  
                case 'TC' 
                     scale_c = 1/gamrnd(1,1/1); 
                    lambda = rand;
                     hyper = [lambda, log(scale_c)];

                    t=abs(hyper(1)).^(1:d);  
                    for dk=1:d
                        for dj=1:d 
                            Ps_temp(dk,dj) =min(t(dk),t(dj));
                        end
                    end   

            end
            
            try 
                L_new = chol(Ps_temp)'* sqrt(exp(hyper(end)));

            catch
                L_new = chol(Ps_temp + 1e-4*eye(d))'* sqrt(exp(hyper(end)));

            end
            eta_new = hyper;
%%
            
            
            params(iter-1).Theta.mu(:,zi) = zeros(d,1); %theta_new; %zeros(d,1);  
            params(iter-1).Theta.Sigma(:,:,zi) = L_new*L_new';%Sigma_new; %L_new*L_new';
            params(iter-1).L(:, :, zi) = L_new; 
            params(iter-1).Psi(zi) = {eta_new};          
            
    else
        [~,~,z_temp] = unique(z);
        K = max(z_temp);
        if K<K_T
            flag = 0;

        
        elseif K==K_T
            K_T = K_T+1;          
            flag = 1;
            
            flag_exp = 1;
            
        	Ps_temp = zeros(d,d);  
        		
            switch kernel_class{1}          
                case 'DC' 
                    scale_c = 1/gamrnd(1,1/1); 
                    lambda = rand;
                    rho = -1+2*rand;
                    hyper = [lambda, rho, log(scale_c)];
                    for dk = 1:d
                        for dj = 1:d

                            Ps_temp(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj)) ;

                        end
                    end
                %  
                case 'TC' 
                     scale_c = 1/gamrnd(1,1/1); 
                    lambda = rand;
                     hyper = [lambda, log(scale_c)];

                    t=abs(hyper(1)).^(1:d);  
                    for dk=1:d
                        for dj=1:d 
                            Ps_temp(dk,dj) =min(t(dk),t(dj));
                        end
                    end   

            end
            
            try 
                L_new = chol(Ps_temp)'* sqrt(exp(hyper(end)));

            catch
                L_new = chol(Ps_temp + 1e-4*eye(d))'* sqrt(exp(hyper(end)));

            end
            eta_new = hyper;
%%
            
            
            params(iter-1).Theta.mu(:,K_T) = zeros(d,1); %theta_new; %zeros(d,1);  
            params(iter-1).Theta.Sigma(:,:,K_T) = L_new*L_new';%Sigma_new; %L_new*L_new';
            params(iter-1).L(:, :, K_T) = L_new; 
            params(iter-1).Psi(K_T) = {eta_new}; 
                        
            % let q(v_k)^(j) = Beta(1,eq_alpha), k=K_T-1
            params(iter).Beta.ak_vec(K_T-1) = 0;
            params(iter).Beta.bk_vec(K_T-1) = 0;
            
            
        end
    end
    
    %
    eq_log_1_vk = zeros(K_T,1);
    eq_log_vk = zeros(K_T,1);
    eq_log_p_y_it = zeros(K_T,1);
    
    if flag==0
        for k=1:K_T
            % calculate eq_log_vk, eq_log_1_vk
            if k==K_T
                eq_log_vk(k) = 0;
            else
                eq_log_vk(k) = psi(params(iter).Beta.ak_vec(k)+1)- psi(params(iter).Beta.ak_vec(k)+params(iter).Beta.bk_vec(k)+ ...
                            params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);
                eq_log_1_vk(k) = psi(params(iter).Beta.bk_vec(k)+ params(iter).alpha.a_alpha/params(iter).alpha.b_alpha) - ...
                              psi(params(iter).Beta.ak_vec(k)+params(iter).Beta.bk_vec(k)+ ...
                              params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);
            end
            
            %calculate eq_log_p_y_it           
            for t=1:T-d
                eq_residual_it = phi_i(t,:)*params(iter-1).Theta.Sigma(:,:,k)*phi_i(t,:)' + ...
                              (data_i(t,:)-phi_i(t,:)*params(iter-1).Theta.mu(:,k))^2;
                eq_log_z_it = psi(params(iter-1).z_it.alpha_it_mat(i,t)) - log(params(iter-1).z_it.beta_it_mat(i,t));%%%%%%
                eq_z_it = params(iter-1).z_it.alpha_it_mat(i,t)/params(iter-1).z_it.beta_it_mat(i,t);
                eq_log_p_y_it(k) =  -0.5*log(2*pi*params(iter-1).R) + 0.5*eq_log_z_it - 1/(2*params(iter-1).R)*eq_z_it*eq_residual_it + eq_log_p_y_it(k);            
            end
            
            %calculate probability, pk
            if k==1
                pk_vec(k) = eq_log_vk(k) + eq_log_p_y_it(k);
            else
                pk_vec(k) = sum(eq_log_1_vk(1:k-1)) + eq_log_vk(k) + eq_log_p_y_it(k);
            end
              
        end

        %normalize
         
        p_ik_vec= exp(pk_vec)/sum(exp(pk_vec));
        %p_ik_vec= pk_vec/sum(pk_vec);
        if any(isnan(p_ik_vec))
            p_ik_vec= pk_vec/sum(pk_vec);
            %p_ik_vec= exp(pk_vec)/sum(exp(pk_vec));
        end
        
        c_p_cell(i) = {p_ik_vec};

        
    elseif flag==1
        
        for k=1:K_T
            % calculate eq_log_vk, eq_log_1_vk
            if k==K_T
                eq_log_vk(k) = 0;
                %params(iter).Theta.mu(:,K_T)
            elseif k==K_T-1
                eq_log_vk(k) = psi(1)- psi(params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);
                eq_log_1_vk(k) = psi(params(iter).alpha.a_alpha/params(iter).alpha.b_alpha) - ...
                              psi(params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);                
                
                
            elseif k<=K_T-2
                eq_log_vk(k) = psi(params(iter).Beta.ak_vec(k)+1)- psi(params(iter).Beta.ak_vec(k)+params(iter).Beta.bk_vec(k)+ ...
                            params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);
                eq_log_1_vk(k) = psi(params(iter).Beta.bk_vec(k)+ params(iter).alpha.a_alpha/params(iter).alpha.b_alpha) - ...
                              psi(params(iter).Beta.ak_vec(k)+params(iter).Beta.bk_vec(k)+ ...
                              params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);         
                
            end
            
            %calculate eq_log_p_y_it           
            for t=1:T-d
                eq_residual = phi_i(t,:)*params(iter-1).Theta.Sigma(:,:,k)*phi_i(t,:)' + ...
                              (data_i(t,:)-phi_i(t,:)*params(iter-1).Theta.mu(:,k))^2;
                eq_log_z_it = psi(params(iter-1).z_it.alpha_it_mat(i,t)) - log(params(iter-1).z_it.beta_it_mat(i,t));
                eq_z_it = params(iter-1).z_it.alpha_it_mat(i,t)/params(iter-1).z_it.beta_it_mat(i,t);
                eq_log_p_y_it(k) = -0.5*log(2*pi*params(iter-1).R) + 0.5*eq_log_z_it - 1/(2*params(iter-1).R)*eq_z_it*eq_residual + eq_log_p_y_it(k);            
            end  
            
            %calculate probability, pk
            if k==1
                pk_vec(k) = eq_log_vk(k) + eq_log_p_y_it(k);
            else
                pk_vec(k) = sum(eq_log_1_vk(1:k-1)) + eq_log_vk(k) + eq_log_p_y_it(k);
            end            
            
        end
        
        % normalize
        p_ik_vec= exp(pk_vec)/sum(exp(pk_vec));
        %p_ik_vec= pk_vec/sum(pk_vec);
        if any(isnan(p_ik_vec))
            p_ik_vec= pk_vec/sum(pk_vec);
            %p_ik_vec= exp(pk_vec)/sum(exp(pk_vec));
        end
        
        c_p_cell(i) = {p_ik_vec};
        
    end
    
    % obtain the label of the ith system
    %z(i) = max(p_ik_vec);
    %[~, z(i)] = max( mnrnd(1,p_ik_vec) ); 
    %[~, z(i)] = max( mnrnd(1000,p_ik_vec) ); 
    [~, z(i)] = max(p_ik_vec);
        
end

params(iter).c = z;
%params(iter).c.p_ik_vec = p_ik_vec;
params(iter).c_p_cell = c_p_cell;
%params(iter).eta = eta;

params(iter).K_T = K_T;
params(iter).K_T_all = K_T_all;

% --------------------------------------------  
% updated theta_k~N(mu_k,Sigma_k)
% --------------------------------------------

% {
temp = 0;
for k=1:K_T
    
    if all(z~=k)
        prod_temp1 = zeros(d,d);
        prod_temp2 = zeros(d,1);

              Ps_temp = zeros(d,d);  
        		
            switch kernel_class{1}          
                case 'DC' 
                    scale_c = 1/gamrnd(1,1/1); 
                    lambda = rand;
                    rho = -1+2*rand;
                    hyper = [lambda, rho, log(scale_c)];
                    for dk = 1:d
                        for dj = 1:d

                            Ps_temp(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj)) ;

                        end
                    end
                %  
                case 'TC' 
                     scale_c = 1/gamrnd(1,1/1); 
                    lambda = rand;
                     hyper = [lambda, log(scale_c)];

                    t=abs(hyper(1)).^(1:d);  
                    for dk=1:d
                        for dj=1:d 
                            Ps_temp(dk,dj) =min(t(dk),t(dj));
                        end
                    end   

            end
            
            try 
                L_new = chol(Ps_temp)'* sqrt(exp(hyper(end)));

            catch
                L_new = chol(Ps_temp + 1e-4*eye(d))'* sqrt(exp(hyper(end)));

            end
            eta_new = hyper;

                params(iter).L(:, :, k) = L_new; 
                params(iter).Psi(k) = {eta_new};  

                num_rand = randperm(N);
                num_2 = 3; 
                index1 = num_rand(1:num_2);

        for i=1:num_2

           phi_i = phi_i_cell{:,:,index1(i)};

           data_i = data_i_cell{:,:,index1(i)};

           for t=1:T-d
               eq_z_it = params(iter-1).z_it.alpha_it_mat(index1(i),t)/params(iter-1).z_it.beta_it_mat(index1(i),t);

               prod_temp1 = prod_temp1 + eq_z_it/params(iter-1).R *phi_i(t,:)'*phi_i(t,:);
               if isnan(prod_temp1(1,1))
                   prod_temp1(1,1)
               end
               prod_temp2 = prod_temp2 + eq_z_it/params(iter-1).R *phi_i(t,:)'*data_i(t);
           end
        end

 
        Sigma_k = eye(d,d)/(prod_temp1+  params(iter).L(:, :, k)*params(iter).L(:, :, k)');
        mu_k = Sigma_k*prod_temp2;
        params(iter).Theta.Sigma(:,:,k) = Sigma_k;
        params(iter).Theta.mu(:, k) = mu_k;



        %{
                num_rand = randperm(N);
                num_2 = 3; 
                index1 = num_rand(1:num_2);

                data_k = data(:,:,index1);  
                phi_k = u_all(:,:,index1);  
                %id_data_k = iddata(data_k,phi_k);
                id_data_k = [];
                E_zK = [];
                D_K = [];
                for itp=1:num_2
                    if itp==1
                        id_data_k =  iddata(data_k(:,:,itp),phi_k(:,:,itp));
                        E_zK = params(iter-1).z_it.alpha_it_mat(index1(itp),:)./params(iter-1).z_it.beta_it_mat(index1(itp),:);
                        %D_K = diag(E_zK)/params(iter-1).R;                     
                    else
                        id_data_k = [id_data_k; iddata(data_k(:,:,itp),phi_k(:,:,itp))];
                        E_zK = [E_zK, params(iter-1).z_it.alpha_it_mat(index1(itp),:)./params(iter-1).z_it.beta_it_mat(index1(itp),:)];

                    end
                end  
                D_K = diag(E_zK)/params(iter-1).R;
                [theta_new,estinfo, ~,~, P_new,Sigma_new,L_new, ~] = rfir_modified(kernel_class{1},id_data_k,d,{eye(size(D_K,1))/D_K},num_2); 
                eta_new = estinfo.Hyperparameter;  

                params(iter).Theta.mu(:,k) = theta_new;%+L_new * mvnrnd(zeros(d,1),eye(d))'; %zeros(d,1);%theta_new+L_new * mvnrnd(zeros(d,1),eye(d))'; 
                params(iter).Theta.Sigma(:,:,k) = Sigma_new; %L_new*L_new';
                params(iter).L(:, :, k) = L_new; 
                params(iter).Psi(k) = {eta_new};     
                       %}
                        
            
    end
       
        
end
%}


for k=1:K_T
   
    if any(z==k)
        prod_temp1 = zeros(d,d);
        prod_temp2 = zeros(d,1);
        for i=1:N

           phi_i = phi_i_cell{:,:,i};
           data_i = data_i_cell{:,:,i};


           p_ik_vec = params(iter).c_p_cell(i);
           p_ik_vec = p_ik_vec{1}; 
           len = max(size(p_ik_vec)); %size(p_ik_vec,2);
           if k>len
               p_ik_vec(k) = 0;
           end
           for t=1:T-d
               eq_z_it = params(iter-1).z_it.alpha_it_mat(i,t)/params(iter-1).z_it.beta_it_mat(i,t);

               prod_temp1 = prod_temp1 + p_ik_vec(k)* eq_z_it/params(iter-1).R *phi_i(t,:)'*phi_i(t,:);
               if isnan(prod_temp1(1,1))
                   prod_temp1(1,1)
               end
               prod_temp2 = prod_temp2 + p_ik_vec(k)* eq_z_it/params(iter-1).R *phi_i(t,:)'*data_i(t);
           end
        end

        %Sigma_k = eye(d,d)/(prod_temp1+  params(iter-1).ker_mat(:, :, k));
        Sigma_k = eye(d,d)/(prod_temp1+  params(iter-1).L(:, :, k)*params(iter-1).L(:, :, k)');
        mu_k = Sigma_k*prod_temp2;
        params(iter).Theta.Sigma(:,:,k) = Sigma_k;
        params(iter).Theta.mu(:, k) = mu_k;
   
    end
        
end
 



% -------------------------------------------- 
% update z_it~G(alpha_it,beta_it)  
% --------------------------------------------
alpha_it_mat = zeros(N,T-d);
beta_it_mat = zeros(N,T-d);
for i=1:N
   phi_i = phi_i_cell{:,:,i};
   data_i = data_i_cell{:,:,i};

   
   p_ik_vec = params(iter).c_p_cell(i);
   p_ik_vec = p_ik_vec{1}; 
   len = max(size(p_ik_vec)); %size(p_ik_vec,2);
%    if k>len
%        p_ik_vec(k) = 0;
%    end
       
   for t= 1:T-d
       alpha_it_mat(i,t) = (params(iter-1).nu+1)/2;
       sum_temp = 0;
       for k=1:K_T
           
           if k>len
               p_ik_vec(k) = 0;
           end
%            sum_temp = sum_temp+ p_ik_vec(k)*phi_i(t,:)*params(iter).Theta.Sigma(:,:,k)*phi_i(t,:)' + ...
%               (data_i(t,:)-phi_i(t,:)*params(iter-1).Theta.mu(:,k))^2;
           sum_temp = sum_temp+ p_ik_vec(k)*(phi_i(t,:)*params(iter).Theta.Sigma(:,:,k)*phi_i(t,:)' + ...
              (data_i(t,:)-phi_i(t,:)*params(iter-1).Theta.mu(:,k))^2);
          
       end
       beta_it_mat(i,t) = sum_temp/(2*params(iter-1).R) + params(iter-1).nu/2;
   end
    params(iter).z_it.alpha_it_mat = alpha_it_mat;
    params(iter).z_it.beta_it_mat = beta_it_mat;
end


end