function [tau,alpha] = compute_tau_student(hp_hat,tau_hat,U,y,TC,N,n,sigma_ls,nu)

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

tau = (alpha+(nu-2)*sigma_ls)/(nu+3);