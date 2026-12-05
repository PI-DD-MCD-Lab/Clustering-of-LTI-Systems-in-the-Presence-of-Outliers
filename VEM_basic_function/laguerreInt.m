xx=sym('x'); 
n = 20;
p = laguerreL(n,xx); 
x = double(solve(p==0, xx)); 
w = x./((n+1).^2.*laguerreL(n+1, x).^2); 


%%
xx=sym('x'); 
n = 10;
a = 1.55; 
b = 0.1+a;
a = a-1;
b = b-1; 
p = jacobiP(n,a,b,xx); 
pp = diff(p,xx); 
x = double(solve(p==0, xx)); 
w = -(2*n+a+b+2)/(n+a+b+1) ...
    * (gamma(n+a+1)*gamma(n+b+1))/(gamma(n+a+b+1)*factorial(n+1)) ...
    * 2.^(a+b) ./ double(subs(pp, x)) ./ jacobiP(n+1,a,b,x); 
x = (x+1)/2;
w = w/2; 

eval(int(exp(-2*xx)*xx^a*(1-xx)^b, xx,0,1))
sum(exp(-2*x).*w)

[t,ww]=gaussjac(n,b,a);
t = (t+1)/2;
ww = ww/2; 
sum(exp(-2*t).*ww)