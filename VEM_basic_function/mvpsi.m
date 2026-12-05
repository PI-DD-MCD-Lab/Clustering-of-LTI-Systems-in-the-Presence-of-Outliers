function a = mvpsi(p, x)

n = ndims(x);
delta = permute((0:p-1)', [n+1 2:n 1]); 
tmp = psi(x - delta/2); 
a = sum(tmp, n+1); 