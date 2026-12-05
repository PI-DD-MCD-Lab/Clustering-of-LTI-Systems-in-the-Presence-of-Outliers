function tau = compute_tau_laplace(hp_hat,tau_hat,U,y,TC,N,n,sigma_ls)

D_hat = diag(1./tau_hat);

K_hat = hp_hat(1)*hp_hat(2).^TC;


% build some convenient guys

P_hat = inv(K_hat*(U'*D_hat*U) + eye(n))*K_hat;

%P = (U'*D*U + inv(K));
C_hat  = P_hat*U'*D_hat;

S = U*P_hat*U';
s = diag(S);
z = U*C_hat*y;

alpha = s + (z-y).^2;

%Good one
tau = .25*sigma_ls*(-1 + sqrt(1 + 8*alpha/sigma_ls));


