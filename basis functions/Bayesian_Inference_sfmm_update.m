%function [l_all_it] = Bayesian_Inference(data,u_all,kernel_class, d, N,T,num_iters, nk, Ns, K, alpha, l, Psi, Theta, Sigma, a_sigma, b_sigma, a_c,b_c, a_alpha, b_alpha, M,step_lambda,step_rho)   
function [paramspi, paramsl, paramsTheta, paramsSigma, paramsPsi] = Bayesian_Inference_sfmm_update(data,u_all,kernel_class, d, N,T,num_iters, nk, Ns, K_max, e0, l, Psi, Theta, Sigma, a_sigma, b_sigma, a_c,b_c, a_e, b_e, step_e, step_lambda,step_rho, pi0,burn_in)  

warning('off')            
l_all_it = []; 
Theta_all_it = {};
Sigma_all_it = [];
Psi_all_it={};
pi0_all_it = []; 
e0_all_it = []; 

% reshape data of ith system, i=1,...,N
Phi_i_all = zeros(T-d,d,N);
Y_i_all = zeros(T-d,N);
for i=1:N
            
    y_i_temp = data(:,:,i);  
    Phi_i_temp = u_all(:,:,i);  
    %id_data_i = iddata(y_i_temp,Phi_i_temp);
    %[Phi_i, Y_i] = data_reshape(id_data_i, d, nk, 1);

    % shift input according to delay
    u_shift = Phi_i_temp(1:end-nk);
    
    % construct regressor matrix using Toeplitz
    Phi_full = toeplitz(u_shift, u_shift(1:d));
    
    % remove invalid initial rows
    Phi_i = Phi_full(d:end,:);
    
    % align output
    Y_i = y_i_temp(nk+d:end); 
    
    Phi_i_all(:,:,i) = Phi_i;
    Y_i_all(:,i) = Y_i;
end

for it=1:num_iters
     
    %%
    
    
    % --------------------------------------------
    % Step 1: sample alpha eq.(26) : dpmm
    % Step 1: sample e0 : sfmm
    % -------------------------------------------- 
    e0_cand = e0 + step_e * randn;
    if e0_cand<=0	
	accep=0;
    else
	temp = 1;
	for k=1:K_max
        	temp = temp*pi0(k);
 
	end
	e0_post_curr = log( gamma(K_max*e0)/(gamma(e0)^K_max )* temp^(e0-1) * gampdf(e0,a_e,1/(b_e*K_max))  );
	%e0_post_curr = log( gamma(K_max*e0)/(gamma(e0)^K_max)* temp^(e0-1) * gampdf(e0,a_e,1/(b_e))  );
 
	e0_post_cand =  log( gamma(K_max*e0_cand)/(gamma(e0_cand)^K_max ) *temp^(e0_cand-1) * gampdf(e0_cand, a_e,1/(b_e*K_max))  );
	%e0_post_cand =  log( gamma(K_max*e0_cand)/(gamma(e0_cand)^K_max ) *temp^(e0_cand-1) * gampdf(e0_cand, a_e,1/(b_e))  );

	accep = min(1, exp(e0_post_cand-e0_post_curr) );

    end
    val_temp = rand; % sample from uniform distribution
    if accep> val_temp
        e0 = e0_cand;
    end
    
    
     
    %%
    % --------------------------------------------------
    % Step 2: sample vk, k=1,...,K_max-1, vK_max=1 :sfmm
    % -------------------------------------------------- 
 

    prob_pi = e0*ones(1,K_max)+Ns';
    pi0 = drchrnd(prob_pi,1);
    
    %%
    % --------------------------------------------
    % Step 2: sample li, i=1,...,N. :dpmm
    % Step 3: sample li, i=1,...,N. :sfmm
    % -------------------------------------------- 
   for i=1:N
       
        Phi_i = Phi_i_all(:,:,i);          
        Y_i = Y_i_all(:,i);   
        log_probs = zeros(K_max,1);  
        li = l(i);
        Ns(li) = Ns(li)-1;
        
        for k=1:K_max
            log_likelihood= logmvnpdf(Y_i, Phi_i*Theta(:,k), Sigma(i) * eye(T-d));
            log_probs(k) = log(pi0(k)) + log_likelihood;       
        end
        
        % --------------------------------------------
        % Normalize probability of li
        % --------------------------------------------
        probs = exp(log_probs -  max(log_probs));
        probs = probs/ sum(probs);         
        
        % --------------------------------------------
        % Draw new label for ith system eq.(30)
        % --------------------------------------------
        [~,l_new] = max(mnrnd(1, probs));   
        l(i) = l_new;
        Ns(l_new) = Ns(l_new)+1;  
%{        
        %K_minus = K;
        
        %Theta_a = zeros(d,M);
        %Psi_a = {};
        
        % sample M auxiliary parameters
        % Theta_a, Psi_a
        for m=1:M            
         

        	Ps_temp = zeros(d,d);  
        		
            switch kernel_class{1}          
            case 'DC' 
                scale_c = 1/gamrnd(a_c,1/b_c); 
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
                 scale_c = 1/gamrnd(a_c,1/b_c); 
                lambda = rand;
                 hyper = [lambda, log(scale_c)];

                t=abs(hyper(1)).^(1:d);  
                for dk=1:d
                    for dj=1:d 
                        Ps_temp(dk,dj) =min(t(dk),t(dj));
                    end
                end         

            case 'SS' 
                 scale_c = 1/gamrnd(a_c,1/b_c); 
                 lambda = rand;
                 hyper = [lambda, log(scale_c)];

                t=abs(hyper(1)).^(1:d); 
                for dk=1:d
                    for dj=1:d
                        Ps_temp(dk,dj) = t(dk)*t(dj)*min(t(dk),t(dj))/2-min(t(dk),t(dj))^3/6;
                    end
                end
            end

            try 
                L_temp = chol(Ps_temp)'* sqrt(exp(hyper(end)));

            catch
                L_temp = chol(Ps_temp + 1e-4*eye(d))'* sqrt(exp(hyper(end)));

            end


            Theta_a(:,m) = L_temp * mvnrnd(zeros(d,1),eye(d))';
            Psi_a(:,:,m) = {hyper};

        end


        li = l(i);
        Ns(li) = Ns(li)-1;
        
        % if  li ~=lj for all j=1,...,i-1,i+1,...,N.      
        if Ns(li)==0

            % decrease K by 1
            K_minus = K- 1; 
            
            % modify the first sample of Theta_a and Psi_a
            Theta_a(:,1) = Theta(:,li);
            Psi_a(:,:,1) = Psi(:,:,li);

            % Delete cluster          
            Ns = Ns(Ns ~= 0);   
            Theta = Theta(:, linspace(1,K,K) ~= li);
            Psi = Psi(:,:, linspace(1,K,K) ~= li ); 

            % relabel lj,  j=1,...,i-1,i+1,...,N.  
            l(l > li) = l(l > li)- 1;
         
        end

        % --------------------------------------------
        % calculate p(li=k|.), k=1,...,K_mins+M. eq.(29)
        % --------------------------------------------        
 
        log_probs = zeros(K_minus + M,1);      

        for k=1:K_minus+ M 

            Phi_i = Phi_i_all(:,:,i);
            %Phi_i = Phi_i{1};            
            Y_i = Y_i_all(:,i);
            %Y_i = Y_i{1};
            
            if k <= K_minus

                % --------------------------------------------
                % crp prior : crp
                % --------------------------------------------
                crp = Ns(k) / (N + alpha - 1);
                log_crp =  log(crp);  

                % --------------------------------------------
                % likelihood of  Y_i
                % --------------------------------------------  

                log_likelihood = logmvnpdf(Y_i, Phi_i*Theta(:,k), Sigma(i)*eye(T-d));
                log_probs(k) = log_crp + log_likelihood; 
            else

                crp_new = (alpha/M ) / (N + alpha - 1);
                log_crp_new = log(crp_new);  

                log_likelihood_new = logmvnpdf(Y_i, Phi_i*Theta_a(:,k-K_minus), Sigma(i) * eye(T-d));
                log_probs(k) = log_crp_new + log_likelihood_new;

                                        
            end

        end
      
            % --------------------------------------------
            % Normalize probability of li
            % --------------------------------------------
            probs = exp(log_probs -  max(log_probs));
            probs = probs/ sum(probs); 

            % --------------------------------------------
            % Draw new label for ith system eq.(30)
            % --------------------------------------------

            %[~,l_new] = max(mnrnd(1, log_probs)); 
            [~,l_new] = max(mnrnd(1, probs));  

            if l_new > K_minus
                K = K_minus + 1;
                
                eta_new = Psi_a(:,:,l_new-K_minus); 
                Psi(:,:,K_minus+1) = eta_new;

                theta_new = Theta_a(:,l_new-K_minus);
                Theta = [Theta,theta_new]; 

                Ns = [Ns;0];
                l_new = K_minus+1;  
                 
            else
                K = K_minus ; 
        	
            end
   
          
        l(i) = l_new;
        Ns(l_new) = Ns(l_new)+1;               
%}       
        
   end


    % --------------------------------------------
    % Step 3: sample eta_k, k=1,...,K. : dpmm
    % Step 4: sample eta_k, k=1,...,K_max : sfmm
    % --------------------------------------------
    Y_k_cell= {};
    Phi_k_cell = {};    
    
    %L_all = zeros(d,d,K);
    L_all = zeros(d,d,K_max);
    
    %for k=1:K
    for k=1:K_max

        % derive Simga_k, Y_k, Phi_k, 
        Y_k = [];
        Phi_k = [];
        lk_equ = size(l (l  == k ),1); 
        index_sigma = find(l == k); % row vector 
        if lk_equ==0
            %sample eta from its prior distribution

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
            L_all(:,:,k) = Ls;
            %theta_k = Ls * mvnrnd(zeros(d,1),eye(d))';
            %Theta(:, k) = theta_k;                 
            
        else
            for ks=1: lk_equ   
                if ks == 1
                    Sigma_k = Sigma(index_sigma(ks)) * eye(T-d);
                else
                    Sigma_k = blkdiag(Sigma_k, Sigma(index_sigma(ks)) * eye(T-d));
                end  

                Y_ij = Y_i_all(:,index_sigma(ks));
                Y_k = [Y_k; Y_ij];
                Phi_ij = Phi_i_all(:,:,index_sigma(ks));
                Phi_k = [Phi_k; Phi_ij];
            end 
        %end

            % calculate a robust p(Y_k|eta_k)in eq(31d) 
            Sigmasqrt_inv = eye(size(Sigma_k,1))/(Sigma_k^0.5);
            Y_k =  Sigmasqrt_inv * Y_k; 
            Phi_k = Sigmasqrt_inv * Phi_k; 
            Y_k_cell(:,:,k) = {Y_k} ;
            Phi_k_cell(:,:,k) = {Phi_k};

            % sample c with eq.(31a)
            eta_curr = Psi(:,:,k);
            eta_curr = eta_curr{1};
            Ps_curr = zeros(d,d); 
            switch kernel_class{1} 

                case 'DC' 

                    hyper = eta_curr;                 
                    for dk = 1:d
                        for dj = 1:d
                            Ps_curr(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj)) ;
                        end
                    end

                 case 'TC'                                         
                    hyper = eta_curr;                
                    t=abs(hyper(1)).^(1:d);  
                    for dk=1:d
                        for dj=1:d
                            Ps_curr(dk,dj) =min(t(dk),t(dj)) ;
                        end
                    end         

                case 'SS'                                
                    hyper = eta_curr;                 
                    t=abs(hyper(1)).^(1:d); 
                    for dk=1:d
                        for dj=1:d
                            Ps_curr(dk,dj) = t(dk)*t(dj)*min(t(dk),t(dj))/2-min(t(dk),t(dj))^3/6 ;
                        end
                    end
            end 

            try
                Ls_curr = chol(Ps_curr)'; 
            catch 

                Ls_curr = chol(Ps_curr + 1e-4*eye(d))'; 
            end
            a_p = a_c+d/2;
            Lsinvthek = Ls_curr\Theta(:,k);
            b_p = b_c+ 0.5*(Lsinvthek'*Lsinvthek );                              
            scale_c = 1/gamrnd(a_p,1/b_p);

            scale_c = log(scale_c);
            eta_curr(end) = scale_c;

            % calculate current marginal likehood
            try
                L_curr = chol(Ps_curr)'* sqrt(exp(eta_curr(end)));
            catch 

                L_curr = chol(Ps_curr + 1e-4*eye(d))'* sqrt(exp(eta_curr(end)));
            end

            Rt = triu(qr([ Phi_k, Y_k]));
            Rt = Rt(1:d+1,:);
            Rt1 = real(triu(qr([Rt(:,1:d)*L_curr Rt(:,d+1);  eye(d) zeros(d,1)])));
            R = Rt1(1:d+1,:); 
            R1 = R(1:d,1:d); 
            marglik_mh_curr = 0.5*R(d+1,d+1)^2 + sum(log(abs(diag(R1)))) + sum(log(diag(Sigma_k^0.5)));

            %R = triu(qr([ Phi_k*L_curr, Y_k; eye(d), zeros(d,1) ]));
            %R1 = R(1:d,1:d);
            %marglik_mh_curr = 0.5*R(d+1,d+1)^2 + sum(log(abs(diag(R1)))) + sum(log(diag(Sigma_k^0.5)));


            % sample lambda, rho with (31b,31c)         
            Ps_cand = zeros(d,d);                     

            switch kernel_class{1}          
                case 'DC'  
                    lambda = eta_curr(1) + step_lambda* randn;  
                    rho = eta_curr(2) + step_rho* randn;  

                    eta_cand = [lambda rho scale_c];
                    if 0 >eta_cand(1)|| eta_cand(1)>=1 || abs(eta_cand(2))>1

                        accep = 0;
                    else
                        hyper = eta_cand;                 
                        for dk = 1:d
                             for dj = 1:d
                                  Ps_cand(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj));
                             end
                        end  
                        try
                            L_cand = chol(Ps_cand)'* sqrt(exp(hyper(end)));
                        catch 
                            L_cand = chol(Ps_cand + 1e-4*eye(d))'* sqrt(exp(hyper(end)));
                        end

                        % calculate candidate marginal likehood
                        Rt = triu(qr([ Phi_k, Y_k]));
                        Rt = Rt(1:d+1,:);
                        Rt1 = real(triu(qr([Rt(:,1:d)*L_cand Rt(:,d+1);  eye(d) zeros(d,1)])));
                        R = Rt1(1:d+1,:); 
                        R1 = R(1:d,1:d); 
                        marglik_mh_cand = 0.5*R(d+1,d+1)^2 + sum(log(abs(diag(R1)))) + sum(log(diag(Sigma_k^0.5)));

                        % calculate acceptance probability with eq.(31d)
                        accep = min(1,  exp( marglik_mh_curr - marglik_mh_cand ));


                    end


                 case 'TC' 

                    lambda = eta_curr(1) + step_lambda* randn;  
                    eta_cand = [lambda scale_c];
                    if 0 >eta_cand(1)|| eta_cand(1)>=1
                        accep = 0;

                    else
                        hyper = eta_cand;                               
                        t=abs(hyper(1)).^(1:d);  
                        for dk=1:d
                            for dj=1:d
                                Ps_cand(dk,dj) =min(t(dk),t(dj))  ;
                            end
                        end   
                        try
                            L_cand = chol(Ps_cand)'* sqrt(exp(hyper(end)));
                        catch 
                            L_cand = chol(Ps_cand + 1e-4*eye(d))'* sqrt(exp(hyper(end)));
                        end

                        % calculate candidate marginal likehood
                        Rt = triu(qr([ Phi_k, Y_k]));
                        Rt = Rt(1:d+1,:);
                        Rt1 = real(triu(qr([Rt(:,1:d)*L_cand Rt(:,d+1);  eye(d) zeros(d,1)])));
                        R = Rt1(1:d+1,:); 
                        R1 = R(1:d,1:d); 
                        marglik_mh_cand = 0.5*R(d+1,d+1)^2 + sum(log(abs(diag(R1)))) + sum(log(diag(Sigma_k^0.5)));

                        % calculate acceptance probability with eq.(31d)
                        accep = min(1,  exp( marglik_mh_curr - marglik_mh_cand ));



                    end

                case 'SS' 

                    lambda = eta_curr(1) + step_lambda* randn;  
                    eta_cand = [lambda  scale_c];
                    if 0 >eta_cand(1)|| eta_cand(1)>=1
                        accep = 0;

                    else
                        hyper = eta_cand;                 
                         t=abs(hyper(1)).^(1:d); 
                        for dk=1:d
                            for dj=1:d
                                Ps_cand(dk,dj) = t(dk)*t(dj)*min(t(dk),t(dj))/2-min(t(dk),t(dj))^3/6 ;
                            end
                        end

                        try
                            L_cand = chol(Ps_cand)'* sqrt(exp(hyper(end)));
                        catch 
                            L_cand = chol(Ps_cand + 1e-4*eye(d))'* sqrt(exp(hyper(end)));
                        end

                        % calculate candidate marginal likehood
                        Rt = triu(qr([ Phi_k, Y_k]));
                        Rt = Rt(1:d+1,:);
                        Rt1 = real(triu(qr([Rt(:,1:d)*L_cand Rt(:,d+1);  eye(d) zeros(d,1)])));
                        R = Rt1(1:d+1,:); 
                        R1 = R(1:d,1:d); 
                        marglik_mh_cand = 0.5*R(d+1,d+1)^2 + sum(log(abs(diag(R1)))) + sum(log(diag(Sigma_k^0.5)));


                        % calculate acceptance probability with eq.(31d)
                        accep = min(1,  exp( marglik_mh_curr - marglik_mh_cand ));


                    end

            end


            val_rand = rand; % sample from uniform distribution
            if accep> val_rand

                eta_curr = eta_cand;
                P = L_cand*L_cand';
                L = L_cand;
            else 

                P = L_curr * L_curr';
                L = L_curr;
            end

            Psi(:,:,k) = {eta_curr}; 
            L_all(:,:,k) = L;

        end
        
    end


    % --------------------------------------------
    % Step 4: sample theta_k, k=1,...,K.: dpmm
    % Step 5: sample theta_k, k=1,...,K.: sfmm
    % --------------------------------------------
    %for k=1:K
    for k=1:K_max
        lk_equ = size(l (l  == k ),1); 
        
        if lk_equ==0 
            % for empty component, sample theta from its prior 
            theta_k = L_all(:,:,k) * mvnrnd(zeros(d,1),eye(d))';
            Theta(:, k) = theta_k;      
        else
            Y_k = Y_k_cell(:,:,k);
            Phi_k = Phi_k_cell(:,:,k);
            Y_k = Y_k{1};
            Phi_k =  Phi_k{1};       

            eta_k = Psi(:,:,k);
            eta_k = eta_k{1}; 

            Rt = triu(qr([ Phi_k, Y_k]));
            Rt = Rt(1:d+1,:);
            Rt1 = real(triu(qr([Rt(:,1:d)*L_all(:,:,k) Rt(:,d+1);  eye(d) zeros(d,1)])));
            R = Rt1(1:d+1,:); 

            R1 = R(1:d,1:d);
            R2 = R(1:d,d+1);
            LR1inv = L_all(:,:,k)/R1; %L*inv(R1);
            mu_tilde = LR1inv*R2;        
            Theta(:,k) = mu_tilde + LR1inv * mvnrnd(zeros(d,1),eye(d))';
        end
    end

    % -------------------------------------------- 
    % Step 5: sample sigma_i^2,i=1:N eq.(33)
    % --------------------------------------------
    for i=1:N
        Phi_i = Phi_i_all(:,:,i);      
        Y_i = Y_i_all(:,i);


        a_hat = a_sigma + (T-d)/2;
        b_hat = b_sigma + 0.5 * (Y_i- Phi_i*Theta(:,l(i)))'*(Y_i- Phi_i*Theta(:,l(i)));
        % sigma0~IG(a,b), 1/sigma0 ~ G(a,1/b) 
        Sigma(i) =  1/gamrnd(a_hat,1/b_hat); % matlab  

    
    end
    
 

    
    fprintf('Iter: %d ',it),disp(l'),  
    if it>burn_in

    e0_all_it = [e0_all_it e0];
    pi0_all_it = [pi0_all_it pi0]; 
    l_all_it = [l_all_it l]; 
    Theta_all_it =[ Theta_all_it {Theta}];
    Sigma_all_it = [Sigma_all_it Sigma]; 
    Psi_all_it = [Psi_all_it {Psi}];
    end
 
    
end

    % paramspi.pi0_all_it = pi0_all_it;
    paramspi.e0_all_it = e0_all_it;
    paramsl.l_all_it = l_all_it;
    paramsTheta.Theta_all_it = Theta_all_it;    
    paramsSigma.Sigma_all_it = Sigma_all_it;
    paramsPsi.Psi_all_it = Psi_all_it;    

 



end