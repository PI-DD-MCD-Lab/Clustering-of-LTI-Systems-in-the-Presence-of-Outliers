function L = marg_lik_idgrey(hyp,y,U,TC,sigma, idgreyFun, aux)

K = hyp(1)*hyp(2).^TC;

C = chol(K); 

m = idgrey2fir(length(TC), idgreyFun, hyp(3:end), 1, aux); 

Z = [C*U'; sqrt(sigma)*eye(numel(y))]; 

H = triu(qr(Z)); H=H(1:numel(y), 1:numel(y)); 

e = H\(y-U*m); 

L = e'*e + sum(log(abs(diag(H))))*2; 

% S = U*K*U' + sigma*eye(numel(y));
% 
% L = symm_invdet(S,y);