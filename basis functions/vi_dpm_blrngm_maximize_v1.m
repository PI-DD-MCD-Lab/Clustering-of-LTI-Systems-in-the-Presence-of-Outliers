
function [ params ]  = vi_dpm_blrngm_maximize_v1(data_i_cell, phi_i_cell, N, T, d,nk, params, iter,kernel_class)

tol = sqrt(eps);
%tol = 1e-2;
lr = 1e-2; 
K_T = params(iter).K_T;
K_T_all = params(iter).K_T_all;
P = zeros(d,d);
opt = optimset('MaxFunEvals',2000,'Display','off');

% updata Psi

for k=1:K_T  
    if any(params(iter).c==k)
    %if tol>0
        flag_chol = 1;
        eta0 = params(iter-1).Psi(k);

        %while flag_chol == 1
            %try
                fun_eta = @(hp) marglik_eta(hp, params(iter), k, d);
                switch kernel_class{1}
                
                    case 'DC'
                        lb = [tol -1+tol -inf];
                        ub = [1-tol 1-tol +inf];
        
%%
                        try
                            hyper = fmincon(fun_eta, eta0{1,1}, [], [], [], [], lb, ub , [], opt);
                            for dk = 1:d
                                for dj = 1:d
                                    P(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj)); 
                                end
                            end  
                            try    
                                L_k = chol(P)'* sqrt(exp(hyper(end)));
                            catch
                                L_k = chol(P+1e-4*eye(d))'* sqrt(exp(hyper(end)));                            
                            end
                            
                        catch 
                            
                            %rand_num = 0.4*rand+0.1;
                            %beta =[0.5:0.1*rand_num:0.9 0.95]';
                            %hpr = [-6:rand_num:10];  
                            beta =[0.5:0.01:0.9 0.95]';
                            hpr = [-6:0.5:10];
                            %hpr = [-6:0.2:10];                        
                            obj = zeros(size(beta,1),size(hpr,2));
                            for nj = 1:size(beta,1)
                                for nm = 1:size(hpr,2)
                                    hpstart = [beta(nj)*ones(1,~strcmp(kernel_class{1}, 'CS')) 0.99*ones(1,sum(strcmp(kernel_class{1}, {'DC'}))) hpr(nm)]';  
                                    P=zeros(d,d);

                                    for dk = 1:d
                                        for dj = 1:d
                                            P(dk,dj) = abs(hpstart(1))^((dk+dj)/2)*hpstart(2)^(abs(dk-dj));% * exp(hyper(end));
                                        end
                                    end                                            




                                    try
                                        L=chol(P)'* sqrt(exp(hpstart(end)));
                                        Linvtheta = L\params(iter).Theta.mu(:,k); %inv(L) * params.Theta.mu(:,k);
                                        obj(nj,nm) = 2*sum(log(diag(L))) + Linvtheta'*Linvtheta + trace((L*L')\params(iter).Theta.Sigma(:,:,k)); %Tr(ABC) = Tr(BCA) = Tr(CAB), 

                                    catch 
                                        obj(nj,nm) = Inf;
                                    end

                                end
                            end

                            [~, ind_bbeta] = min(obj(:));
                            [indr, indc] = ind2sub([nj nm],ind_bbeta);

                            try 
                                hyper_k = [beta(indr)*ones(1,~strcmp(kernel_class{1}, 'CS')) 0.99*ones(1,sum(strcmp(kernel_class{1}, {'DC'}))) hpr(indc)]';
                                hyper_k = fmincon(fun_eta, hyper_k, [], [], [], [], lb, ub , [], opt);
                                P=zeros(d,d);

                                for dk = 1:d
                                    for dj = 1:d
                                        P(dk,dj) = abs(hyper_k(1))^((dk+dj)/2)*hyper_k(2)^(abs(dk-dj));% * exp(hyper(end));
                                    end
                                end                                            

                                L=chol(P)'* sqrt(exp(hyper_k(end)));
                                %Linvtheta = L\params(iter).Theta.mu(:,k); %inv(L) * params.Theta.mu(:,k);
                                %obj_k = 2*sum(log(diag(L))) + Linvtheta'*Linvtheta + trace((L*L')\params(iter).Theta.Sigma(:,:,k)); %Tr(ABC) = Tr(BCA) = Tr(CAB), 


                            catch

                            	try 
                                    L=chol(P+1e-4*eye(d))'* sqrt(exp(hyper_k(end)));
                                    L_k = L;
                                    hyper = hyper_k;
                                catch          
                                    L_k = params(iter-1).L(:,:,k);   
                                    hyper =  eta0{1,1} ; 
                            	end

                            end
                        
                         end
                        
                                            
                end
                
                flag_chol = 0;
                params(iter).Psi(k) = {hyper};
                params(iter).L(:,:,k) = L_k;

            %catch
                
                        %{
                        rand_num = 0.3*rand+0.2;
                        beta =[0.5:0.1*rand_num:0.9 0.95]';
                        hpr = [-6:rand_num:10];  
                     
                        obj = zeros(size(beta,1),size(hpr,2));
                        for nj = 1:size(beta,1)
                            for nm = 1:size(hpr,2)
                                hpstart = [beta(nj)*ones(1,~strcmp(kernel_class{1}, 'CS')) 0.99*ones(1,sum(strcmp(kernel_class{1}, {'DC'}))) hpr(nm)]';  
                                %hpstart = [beta(nj)*ones(1,~strcmp(kernel_class{1}, 'CS')) hpr(nm)]'; %0.99*ones(1,sum(strcmp(kernel{ni}, {'DC','OB2'}))) 
                                %obj(nj,nm) = nglglklhd_simp(hpstart,Rti,Ney,kernel_class(1),Sigma,[0 nb(ni)+1-nk(ni)], [0 length(hpstart)],lbi,ubi   ,Phi,y);
                                P=zeros(d,d);
                                switch kernel_class{1}
                                    case 'TC'
                                        lb = [tol -inf];
                                        ub = [1-tol  +inf];                                      
                                        t=abs(hpstart(1)).^(1:d);  
                                        for dk=1:d
                                            for dj=1:d
                                                P(dk,dj) =min(t(dk),t(dj))  ;
                                            end
                                        end        
                                    case 'DC'
                                        lb = [tol -1+tol -inf];
                                        ub = [1-tol 1-tol +inf];                                        
                                        for dk = 1:d
                                            for dj = 1:d
                                                P(dk,dj) = abs(hpstart(1))^((dk+dj)/2)*hpstart(2)^(abs(dk-dj));% * exp(hyper(end));
                                            end
                                        end                                            
                                end



                                try
                                    L=chol(P)'* sqrt(exp(hpstart(end)));
                                    Linvtheta = L\params(iter).Theta.mu(:,k); %inv(L) * params.Theta.mu(:,k);
                                    obj(nj,nm) = 2*sum(log(diag(L))) + Linvtheta'*Linvtheta + trace((L*L')\params(iter).Theta.Sigma(:,:,k)); %Tr(ABC) = Tr(BCA) = Tr(CAB), 
                                    
                                catch 
                                    %L=chol(P+ 1e-4*eye(d))'* sqrt(exp(hyper(end)));
                                    obj(nj,nm) = Inf;
                                end


                                
                                %obj(nj,nm) = marglik_eta(hpstart, params, k, d);
                            end
                        end
                        
                        [~, ind_bbeta] = min(obj(:));
                        [indr, indc] = ind2sub([nj nm],ind_bbeta);
                        %hyper = [beta(indr) hpr(indc)];
                        try 
                            hyper = [beta(indr)*ones(1,~strcmp(kernel_class{1}, 'CS')) 0.99*ones(1,sum(strcmp(kernel_class{1}, {'DC'}))) hpr(indc)]';
                            hyper = fmincon(fun_eta, hyper, [], [], [], [], lb, ub , [], opt);
                        catch
                            hyper = [beta(indr)*ones(1,~strcmp(kernel_class{1}, 'CS')) 0.99*ones(1,sum(strcmp(kernel_class{1}, {'DC'}))) hpr(indc)]';
                            
                        end
                        
                        switch kernel_class{1}
                            case 'TC'
                                t=abs(hyper(1)).^(1:d);  
                                for dk=1:d
                                    for dj=1:d
                                        P(dk,dj) =min(t(dk),t(dj))  ;
                                    end
                                end   
                                
                            case 'DC'
                                for dk = 1:d
                                    for dj = 1:d
                                        P(dk,dj) = abs(hpstart(1))^((dk+dj)/2)*hpstart(2)^(abs(dk-dj));% * exp(hyper(end));
                                    end
                                end                                 
                                
                        end

                        try
                            L_k = chol(P)'* sqrt(exp(hyper(end)));
                            params(iter).Psi(k) = {hyper};  
                            params(iter).L(:,:,k) = L_k;

                        catch
                            %L_k = chol(P+1e-4*eye(d))'* sqrt(exp(hyper(end)));
                            params(iter).Psi(k) = params(iter-1).Psi(k);  
                            params(iter).L(:,:,k) =params(iter-1).L(:,:,k);

                        end                        
                         
                        flag_chol = 0;
                        %}

            %end
        %end
        
    else
            
    
    end
end


% -------------------------------------------- 
% update nu
% --------------------------------------------
try
    fun_nu_neg  = @(hp) marglik_nu(hp, params(iter),N,T,d);
    lb = tol; ub = +inf;
    nu = fmincon(fun_nu_neg, params(iter-1).nu, [], [], [], [], lb, ub ,[], opt);
    %nu = fmincon(fun_nu_neg, params(1).nu, [], [], [], [], lb, ub ,[], opt);
    params(iter).nu = nu;
    if nu>30
        params(iter).nu = 30;
    end
catch
    % approximation
    Ez = params(iter).z_it.alpha_it_mat./params(iter).z_it.beta_it_mat;
    eq_log_Z_mat = psi(params(iter).z_it.alpha_it_mat)-log(params(iter).z_it.beta_it_mat);
    ebar = (sum(Ez(:))-sum(eq_log_Z_mat(:)))/(N*(T-d));
    eta_z = 1/(ebar-1) + .44*(1-2*atan(ebar/2.3)/pi); 
    params(iter).nu = eta_z;
    if eta_z>30
        params(iter).nu = 30;
    end

end
 
% -------------------------------------------- 
% update R
% --------------------------------------------
S_R = 0;
for i=1:N
    %data_i = data(:,:,i);  
    %phi_i = u_all(:,:,i);  
    %id_data_i = iddata(data_i,phi_i);    
    %[phi_i,data_i] = data_reshape(id_data_i,d,nk,1); 
    phi_i = phi_i_cell{:,:,i};
    data_i = data_i_cell{:,:,i};

    
    p_ik_vec = params(iter).c_p_cell(i);
    p_ik_vec = p_ik_vec{1}; 
    len = max(size(p_ik_vec)); %size(p_ik_vec,2);
        
    for t=1:T-d
        eq_z_it = params(iter).z_it.alpha_it_mat(i,t)/params(iter).z_it.beta_it_mat(i,t);
        for k=1:K_T
            
            if k>len
               p_ik_vec(k) = 0;
            end
                   
            eq_residual_it_k = phi_i(t,:)*params(iter).Theta.Sigma(:,:,k)*phi_i(t,:)' + ...
                          (data_i(t,:)-phi_i(t,:)*params(iter).Theta.mu(:,k))^2;
            S_R = S_R + p_ik_vec(k) *  eq_z_it * eq_residual_it_k;
        end
    end
end
params(iter).R = max(S_R/(N*(T-d)), tol);
params(iter).S_R = S_R;


end