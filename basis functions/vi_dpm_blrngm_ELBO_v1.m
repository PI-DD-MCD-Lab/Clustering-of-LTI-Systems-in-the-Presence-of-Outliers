%function ELBO = vi_dpm_blrngm_ELBO(params, N, T, d, eq_residual_mat, eq_log_Z_mat, z_alpha_mat, z_beta_mat, iter)
function [params] = vi_dpm_blrngm_ELBO_v1(params, N, T, d, iter,maxiter,flag_exp)
%tol_ELBO = 0.1e3;

K_T = params(iter).K_T;
K_T_all = params(iter).K_T_all;
%%
% compute eq_log_palpha
%alpha = params(iter).alpha;
eq_log_palpha = (params(iter).alpha.a- 1)*(psi(params(iter).alpha.a_alpha)- log(params(iter).alpha.b_alpha))- ...
                 params(iter).alpha.b*params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + ...
                 params(iter).alpha.a*log(params(iter).alpha.b) - log(gamma(params(iter).alpha.a));

% compute eq_log_pvk_sum
eq_log_pvk_sum = 0;
eq_log_1_vk = zeros(K_T,1);
eq_log_vk = zeros(K_T,1);


if iter==1
    K_T_temp = K_T_all(iter);
else
    K_T_temp = K_T_all(iter-1);
end

for k=1:K_T-1
    if k<= K_T_temp-1
        eq_log_1_vk(k) = psi(params(iter).Beta.bk_vec(k) + params(iter).alpha.a_alpha/params(iter).alpha.b_alpha ) - ...
                      psi(params(iter).Beta.ak_vec(k) + params(iter).Beta.bk_vec(k) + params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);                               
         
        eq_log_pvk = psi(params(iter).alpha.a_alpha) - log(params(iter).alpha.b_alpha)+...
                     (params(iter).alpha.a_alpha/params(iter).alpha.b_alpha -1)*eq_log_1_vk(k);
        eq_log_vk(k) = psi(params(iter).Beta.ak_vec(k)+1)- psi(params(iter).Beta.ak_vec(k)+params(iter).Beta.bk_vec(k)+ ...
                            params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);      
    else 
        eq_log_1_vk(k) = psi(params(iter).alpha.a_alpha/params(iter).alpha.b_alpha ) - ...
                      psi(params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);                               
           
        eq_log_pvk = psi(params(iter).alpha.a_alpha) - log(params(iter).alpha.b_alpha)+...
                     (params(iter).alpha.a_alpha/params(iter).alpha.b_alpha -1)*eq_log_1_vk(k);    
        eq_log_vk(k) = psi(params(iter).Beta.ak_vec(k)+1)- psi(params(iter).Beta.ak_vec(k)+params(iter).Beta.bk_vec(k)+ ...
                            params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1); 
    end
    eq_log_pvk_sum = eq_log_pvk_sum + eq_log_pvk; 
end


% compute eq_log_pci_sum
eq_log_pci_sum = 0;

for i=1:N
    
   p_ik_vec = params(iter).c_p_cell(i);
   p_ik_vec = p_ik_vec{1}; 
   len = size(p_ik_vec,1);
%    if k>len
%        p_ik_vec(k) = 0;
%    end
       
    sum_temp_i = 0;
    for k=1:K_T
        if k>len
           p_ik_vec(k) = 0;
        end
               
        if k==1
            sum_temp_i = p_ik_vec(k)*eq_log_vk(k)+sum_temp_i;
        elseif k==K_T
            sum_temp_i = p_ik_vec(k)*sum(eq_log_1_vk(1:k-1)) +sum_temp_i;
        elseif 1<k && k<K_T
            sum_temp_i = p_ik_vec(k)*(sum(eq_log_1_vk(1:k-1)) + eq_log_vk(k)) + sum_temp_i;
        end
    end
    eq_log_pci_sum = eq_log_pci_sum + sum_temp_i;
end



% compute eq_log_pthetak_sum
eq_log_pthetak_sum = 0;
for k=1:K_T
    L = params(iter).L(:, :, k);
    Linvtheta = L\params(iter).Theta.mu(:,k); %inv(L) * params(iter).Theta(:,k);
    eq_log_pthetak = -d/2*(log(2*pi)) -0.5* ( 2*sum(log(diag(L))) )- 0.5*( Linvtheta'*Linvtheta + trace((L*L')\params(iter).Theta.Sigma(:,:,k)) ); %Tr(ABC) = Tr(BCA) = Tr(CAB), 
    eq_log_pthetak_sum = eq_log_pthetak_sum + eq_log_pthetak;
end


% compute eq_log_pz_it_sum
temp1 = 0;
temp_log1 = 0;
for i=1:N
    for t=1:T-d
        temp1 = temp1 + params(iter).z_it.alpha_it_mat(i,t)/params(iter).z_it.beta_it_mat(i,t);
        temp_log1 = temp_log1 + psi(params(iter).z_it.alpha_it_mat(i,t)) - log(params(iter).z_it.beta_it_mat(i,t));
    end
end
eq_log_pz_it_sum = (params(iter).nu/2 -1)*temp_log1 - params(iter).nu/2*temp1 + ...
                    N*(T-d)*(params(iter).nu/2*log(params(iter).nu/2)-log(gamma(params(iter).nu/2)));
 
               
% compute eq_log_py_it_sum
eq_log_py_it_sum = 0.5*temp_log1 - N*(T-d)/2*log(2*pi*params(iter).R)-1/(2*params(iter).R)*params(iter).S_R;


%%
% compute eq_log_qalpha
eq_log_qalpha = (params(iter).alpha.a_alpha- 1)*psi(params(iter).alpha.a_alpha) + log(params(iter).alpha.b_alpha)-...
                 params(iter).alpha.a_alpha - log(gamma(params(iter).alpha.a_alpha));

% compute eq_log_qvk_sum
 eq_log_qvk_sum = 0;
for k=1:K_T-1
    if k<=K_T_temp-1
        ak_bar = params(iter).Beta.ak_vec(k);
        bk_bar = params(iter).Beta.bk_vec(k);
        
        eq_log_vk = psi(  params(iter).Beta.ak_vec(k) + 1 )-psi(params(iter).Beta.ak_vec(k) + params(iter).Beta.bk_vec(k) + params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);            
        eq_log_1_vk = psi( params(iter).Beta.bk_vec(k) + params(iter).alpha.a_alpha/params(iter).alpha.b_alpha )-psi(params(iter).Beta.ak_vec(k) + params(iter).Beta.bk_vec(k) + params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);            
        eq_log_qvk = log(gamma(ak_bar + 1 + bk_bar + params(iter).alpha.a_alpha/params(iter).alpha.b_alpha  )/ ...
                         (gamma(ak_bar + 1) * gamma(bk_bar + params(iter).alpha.a_alpha/params(iter).alpha.b_alpha ) ) ) ...
                     + ak_bar* eq_log_vk + (bk_bar+params(iter).alpha.a_alpha/params(iter).alpha.b_alpha-1)*eq_log_1_vk;
        eq_log_qvk_sum =  eq_log_qvk_sum + eq_log_qvk;        
    else
        ak_bar = 0;
        bk_bar = 0;
        
        eq_log_vk = psi(1)-psi(params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);            
        eq_log_1_vk = psi(params(iter).alpha.a_alpha/params(iter).alpha.b_alpha )-psi(params(iter).alpha.a_alpha/params(iter).alpha.b_alpha + 1);            
        eq_log_qvk = log(gamma(ak_bar + 1 + bk_bar + params(iter).alpha.a_alpha/params(iter).alpha.b_alpha  )/ ...
                         (gamma(ak_bar + 1) * gamma(bk_bar + params(iter).alpha.a_alpha/params(iter).alpha.b_alpha ) ) ) ...
                     + ak_bar* eq_log_vk + (bk_bar+params(iter).alpha.a_alpha/params(iter).alpha.b_alpha-1)*eq_log_1_vk;
        eq_log_qvk_sum =  eq_log_qvk_sum + eq_log_qvk;           
    end

 end


% compute eq_log_qci_sum
eq_log_qci_sum = 0;
for i=1:N
   p_ik_vec = params(iter).c_p_cell(i);
   p_ik_vec = p_ik_vec{1}; 
   len = size(p_ik_vec,1);
%    if k>len
%        p_ik_vec(k) = 0;
%    end

    eq_log_qci = 0;
    for k=1:K_T
        if k>len
           %eq_log_qci = eq_log_qci;
        else
            %eq_log_qci = eq_log_qci + p_ik_vec(k)*log(p_ik_vec(k));
            eq_log_qci = eq_log_qci + log(exp(p_ik_vec(k))+ p_ik_vec(k));
        end        
        
    end
    eq_log_qci_sum = eq_log_qci_sum + eq_log_qci;
end

% for i=1:N
%     eq_log_qci = 0;
%     for k=1:K
%         if params(iter).pi_ci(k) == 0
%             eq_log_qci = eq_log_qci + eps*log(eps);
%         else
%             eq_log_qci = eq_log_qci + params(iter).pi_ci(k)*log(params(iter).pi_ci(k));
%         end
%     end
%     eq_log_qci_sum = eq_log_qci_sum + eq_log_qci;
% end

% compute eq_log_qthetak_sum
eq_log_qthetak_sum = 0;
for k=1:K_T
    try
        L = chol(params(iter).Theta.Sigma(:, :, k))';  
    catch 
        L = chol(params(iter).Theta.Sigma(:, :, k) + 1e-4*eye(d))';
    end 
    eq_log_qthetak = -0.5*d -0.5*d*log(2*pi) -0.5*( 2*sum(log(diag(L))) );
    %eq_log_qthetak = -0.5*d -0.5*d*log(2*pi) -0.5*log(det(params(iter).Theta.Sigma(:, :, k)));
    eq_log_qthetak_sum = eq_log_qthetak_sum + eq_log_qthetak;
end

 
% compute eq_log_qz_it_sum
eq_log_qz_it_sum = 0;
for i=1:N
    eq_log_qz_it = 0;
   for j=1:T-d
       eq_log_qz_it = eq_log_qz_it + params(iter).z_it.alpha_it_mat(i,t)*log(params(iter).z_it.beta_it_mat(i,t)) + (params(iter).z_it.alpha_it_mat(i,t)-1)*(psi(params(iter).z_it.alpha_it_mat(i,t)) - log(params(iter).z_it.beta_it_mat(i,t))) ...
                      - params(iter).z_it.beta_it_mat(i,t)*(params(iter).z_it.alpha_it_mat(i,t)/params(iter).z_it.beta_it_mat(i,t)) - log(gamma(params(iter).z_it.alpha_it_mat(i,t)));
   end
   eq_log_qz_it_sum = eq_log_qz_it_sum + eq_log_qz_it;
end


%%
%compute ELBO

    if iter <= 0.99*maxiter
        ELBO = eq_log_palpha+ eq_log_pvk_sum + eq_log_pci_sum + eq_log_pz_it_sum + eq_log_py_it_sum - eq_log_qalpha - eq_log_qvk_sum - eq_log_qci_sum - eq_log_qthetak_sum - eq_log_qz_it_sum;
        params(iter).ELBO = ELBO;
    else
        ELBO_cand = eq_log_palpha+ eq_log_pvk_sum + eq_log_pci_sum + eq_log_pz_it_sum + eq_log_py_it_sum - eq_log_qalpha - eq_log_qvk_sum - eq_log_qci_sum - eq_log_qthetak_sum - eq_log_qz_it_sum;
        if ELBO_cand>= params(iter-1).ELBO
            params(iter).ELBO = ELBO_cand;
        else
            params(iter) = params(iter-1);
        end
    end

%{
if flag_exp ==0 % no expension in K_T
    if iter <= 0.9*maxiter
        ELBO = eq_log_palpha+ eq_log_pvk_sum + eq_log_pci_sum + eq_log_pz_it_sum + eq_log_py_it_sum - eq_log_qalpha - eq_log_qvk_sum - eq_log_qci_sum - eq_log_qthetak_sum - eq_log_qz_it_sum;
        params(iter).ELBO = ELBO;
    else
        ELBO_cand = eq_log_palpha+ eq_log_pvk_sum + eq_log_pci_sum + eq_log_pz_it_sum + eq_log_py_it_sum - eq_log_qalpha - eq_log_qvk_sum - eq_log_qci_sum - eq_log_qthetak_sum - eq_log_qz_it_sum;
        if ELBO_cand>= params(iter-1).ELBO
            params(iter).ELBO = ELBO_cand;
        else
            params(iter) = params(iter-1);
        end
    end
else
    ELBO_cand = eq_log_palpha+ eq_log_pvk_sum + eq_log_pci_sum + eq_log_pz_it_sum + eq_log_py_it_sum - eq_log_qalpha - eq_log_qvk_sum - eq_log_qci_sum - eq_log_qthetak_sum - eq_log_qz_it_sum;
    %if ELBO_cand >= params(iter-1).ELBO
    if ELBO_cand >= params(iter-1).ELBO - abs(0.1*params(iter-1).ELBO)
        params(iter).ELBO = ELBO_cand;
    else
        params(iter) = params(iter-1);
    end
    
end
%}

end