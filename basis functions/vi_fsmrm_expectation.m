function [params] = vi_fsmrm_expectation(data_i_cell, phi_i_cell,  N, T, d,nk, params,iter,kernel_class)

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

    for k=1:K_T-1
        eq_log_1_vk = psi(params(iter-1).Beta.bk_vec(k) + params(iter-1).alpha.a_alpha/params(iter-1).alpha.b_alpha ) - ...
                      psi(params(iter-1).Beta.ak_vec(k) + params(iter-1).Beta.bk_vec(k) + params(iter-1).alpha.a_alpha/params(iter-1).alpha.b_alpha + 1);                               
        eq_log_1_vk_sum = eq_log_1_vk_sum + eq_log_1_vk;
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

for i=1:N
    
    % give data
    phi_i = phi_i_cell{:,:,i};
    data_i = data_i_cell{:,:,i};
           
    %
    eq_log_1_vk = zeros(K_T,1);
    eq_log_vk = zeros(K_T,1);
    eq_log_p_y_it = zeros(K_T,1);
    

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

    
    % obtain the label of the ith system
    [~, z(i)] = max(p_ik_vec);
        
end

params(iter).c = z;
params(iter).c_p_cell = c_p_cell;

params(iter).K_T = K_T;
params(iter).K_T_all = K_T_all;

% --------------------------------------------  
% updated theta_k~N(mu_k,Sigma_k)
% --------------------------------------------

for k=1:K_T
   
    %if any(z==k)
        prod_temp1 = zeros(d,d);
        prod_temp2 = zeros(d,1);
        for i=1:N

           phi_i = phi_i_cell{:,:,i};
           data_i = data_i_cell{:,:,i};


           p_ik_vec = params(iter).c_p_cell(i);
           p_ik_vec = p_ik_vec{1}; 
           len = max(size(p_ik_vec)); 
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

        Sigma_k = eye(d,d)/(prod_temp1+  params(iter-1).L(:, :, k)*params(iter-1).L(:, :, k)');
        mu_k = Sigma_k*prod_temp2;
        params(iter).Theta.Sigma(:,:,k) = Sigma_k;
        params(iter).Theta.mu(:, k) = mu_k;
   
    %end
        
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
       
   for t= 1:T-d
       alpha_it_mat(i,t) = (params(iter-1).nu+1)/2;
       sum_temp = 0;
       for k=1:K_T
           
           if k>len
               p_ik_vec(k) = 0;
           end
           sum_temp = sum_temp+ p_ik_vec(k)*(phi_i(t,:)*params(iter).Theta.Sigma(:,:,k)*phi_i(t,:)' + ...
              (data_i(t,:)-phi_i(t,:)*params(iter-1).Theta.mu(:,k))^2);
          
       end
       beta_it_mat(i,t) = sum_temp/(2*params(iter-1).R) + params(iter-1).nu/2;
   end
    params(iter).z_it.alpha_it_mat = alpha_it_mat;
    params(iter).z_it.beta_it_mat = beta_it_mat;
end


end