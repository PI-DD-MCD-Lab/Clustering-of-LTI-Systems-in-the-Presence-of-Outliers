a = 1.5;
b = .1; 
z = -logspace(-1, 3, 200); 
tic
v1 = hypgeo1F1R(b, a+b, -z)*gamma(a+b).*exp(z);
toc
v2 = hypgeo1F1R(a,a+b, z)*gamma(a+b); 
v3 = hypgeo1F1(a,b,z); 
v4 = hypgeo1F1f(a,b,z);
tic
% fp = py.mpmath.mp; 
v5 = arrayfun(@(x)double(py.float(py.mpmath.hyp1f1(a,a+b,x))), z); 
toc
tic
v0 = hypergeom(a,a+b,z); 
toc
rc = @(x,x0) max(abs(x-x0)./abs(x0)); 

rc(v1,v0)
rc(v2,v0)
rc(v3,v0)
rc(v4,v0)
rc(v5, v0)

%%
nu = 5;
s = nu/(nu-2);
a=(nu+1)/2;
b = 1.9; 
x=-10:.1:10; 
pb = gamma(a)*gamma(a+b-1/2)/gamma(a-1/2)/sqrt(2*pi)*hypgeo1F1R(a, a+b, -x.^2/2);
py = exp(-x.^2/2)/sqrt(2*pi); 
pt = (1+x.^2/(s*nu)).^(-(nu+1)/2)*gamma((nu+1)/2) / gamma(nu/2)/sqrt(nu*s*pi);
plot(x, [pb; py; pt]);
legend('b', 'g', 't')