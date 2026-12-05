function g_lp = reg_sysid_laplace(y,u,n)

% reg_sysid_laplace: estimates an impulse response model of length n having
% u as an input and y as an output. The noise model is assumed to be white,
% and having a Laplacian distribution with variance \sigma^2. The algorithm uses
% the EM method (convergence criteria are automatically set in this
% function).

N = numel(y);
U = T(u,N,n);

TC = ones(n,1)*[1:n];
TC = max(TC,TC');

% Get \sigma^2

g_ls = U\y;
sigma_ls = (norm(y-U*g_ls)^2)/(N-n);

EM_iterations = 500;    % Max number of EM iterations



hp_EM = [10 .7];         % Initial values of hyperparameters
tau_EM = sigma_ls*ones(1,N); % Initial values of auxiliary variables tau
theta_EM = [hp_EM tau_EM];

for pp = 1:EM_iterations

    tau_p = compute_tau_laplace(hp_EM,tau_EM,U,y,TC,N,n,sigma_ls);  % Update tau
    hp_p = Q_2_s(y,U,theta_EM,TC); % Update hyperparameters

    theta_p = [hp_p tau_p'];

    if norm(theta_p-theta_EM)/norm(theta_EM) < 10^-3 % Verify convergence

        theta_EM = theta_p;
        hp_EM = hp_p;
        tau_EM = tau_p;
        break

    end

    theta_EM = theta_p;
    hp_EM = hp_p;
    tau_EM = tau_p;
end

 D = diag(theta_EM(3:end));
K_EM = theta_EM(1)*theta_EM(2).^TC;
g_lp = K_EM*U'*inv(U*K_EM*U' + D*eye(N))*y;
 
