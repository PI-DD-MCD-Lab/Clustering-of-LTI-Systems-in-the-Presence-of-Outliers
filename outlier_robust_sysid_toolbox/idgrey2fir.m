function m = idgrey2fir(n, idgreyFun, par, Ts, aux)
[A,B,C,D] = idgreyFun(par, Ts, aux); 
C = C(1,:); 
D = D(1,:); 

m = zeros(n, 1); 
m(1) = D;
AkB = B; 
for ii = 2:n
    m(ii) = C*AkB;
    AkB = A*AkB; 
end


sin(1); 