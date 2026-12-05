function [g_st, Pst, nuhat, sigma_ls, hphat] = reg_sysid_student_better_init(y,u,n,nu_input)

% reg_sysid_student: estimates an impulse response model of length n having
% u as an input and y as an output. The noise model is assumed to be white,
% and having a Student's t-distribution with unknown degrees of freedom \nu and variance \sigma^2. These
% are automatically estimated by the algorithm (\nu is selected from a pool
% of candidate values - see below the vector nu_set, unless the argument nu_input is set). The algorithm uses
% the EM method (convergence criteria are automatically set in this
% function).

N = numel(y);
y = y(:);
u = u(:);

U = T(u,N,n);

TC = ones(n,1)*[1:n];
TC = max(TC,TC');

% Get \sigma^2

g_ls = U\y;
sigma_ls = (norm(y-U*g_ls)^2)/(N-n);

EM_iterations = 500;    % Max number of EM iterations

if nargin == 3
    nu_set = [2.05 2.1 2.25 2.5 2.75 3 5 7.5 10 15 50]; % Candidate values of nu in the Student t model
else
    nu_set = nu_input;
end

% Estimate a model for each value of nu_set

% improved grid, same as previous! 
hp_grid = combvec(-5:5:5, .55:.1:.95)'; 

for jj = 1:size(hp_grid, 1)
    for hh = 1:numel(nu_set)

        nu = nu_set(hh);
        hp_EM = hp_grid(jj,:);         % Initial values of hyperparameters
        tau_EM = sigma_ls*ones(1,N); % Initial values of auxiliary variables tau
        theta_EM = [hp_EM tau_EM];

        for pp = 1:EM_iterations

            tau_p = compute_tau_student(hp_EM,tau_EM,U,y,TC,N,n,sigma_ls,nu); % Update tau
            hp_p = Q_2_s(y,U,theta_EM,TC); % Update hyperparameters

            theta_p = [hp_p tau_p'];

            if norm(theta_p-theta_EM)/norm(theta_EM) < 10^-6 % Verify convergence

                theta_EM = theta_p;
                hp_EM = hp_p;
                tau_EM = tau_p;
                break

            end

            theta_EM = theta_p;
            hp_EM = hp_p;
            tau_EM = tau_p;
        end

        %Compute likelihood of nu (note: the method is different from the one
        %described in the paper, but it is more stable!)
        hp{jj,hh} = hp_EM; 
        D = diag(tau_EM);
        K = hp_EM(1)*hp_EM(2).^TC;
        S_y = U*K*U'+D;
        L_y = chol(S_y); L_m = inv(L_y);
        L(jj,hh) = sum(log(diag(L_y).^2)) + norm(y'*L_m)^2;


        % get g(nu)
        K_EM = theta_EM(1)*theta_EM(2).^TC;
        tmp = K_EM*U'*inv(U*K_EM*U' + D*eye(N)); 
        P{jj,hh} = K_EM - tmp*U*K_EM; 
        g_nu(:,jj,hh) = K_EM*U'*inv(U*K_EM*U' + D*eye(N))*y;

        %Compute likelihood of nu (method of the paper)
    %     
    %      L(hh) = - N*log(gamma(.5*(nu+1))) + N*log(gamma(.5*nu)) + .5*N*log(nu-2) ... 
    %          + .5*(nu+1)*sum(log(1+((y-U*g_nu(:,hh)).^2)/(sigma_ls*(nu-2))));
    %     




    end
end

[~,i] = min(L(:));
[i1,i2]=ind2sub(size(L), i); 
g_st = g_nu(:,i1,i2);
nuhat = nu_set(i2); 
Pst = inv(chol(P{i1,i2})'); 
hphat = hp{i1,i2}; 



