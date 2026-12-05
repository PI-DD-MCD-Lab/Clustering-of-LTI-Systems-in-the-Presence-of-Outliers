function L = marg_lik(hyp,y,U,TC,sigma)

K = hyp(1)*hyp(2).^TC;

S = U*K*U' + sigma*eye(numel(y));

L = symm_invdet(S,y);