% create lookup table for nu optimization. 

ebar = 1+logspace(-2, 2, 300); 
n = length(ebar);
maxval = NaN(1,n); val=maxval; 
fun = @(nu, ebar) nu/2*ebar + gammaln(nu/2) -nu/2*log(nu/2); 
for ii = 1:n
    
    [val(ii), maxval(ii)] = fminunc(@(x)fun(abs(x), ebar(ii)), 20,optimoptions('fminunc', 'OptimalityTolerance', 1e-12));
end


% 
% %%
% clf(figure(99))
% semilogx(ebar-1, [abs(val)]);%+(-1./(ebar-1) - .32*(-2/pi*atan(log10(ebar)/0.4)+1) )])%-.44*(-2/pi*atan(ebar/2.3)+1))])% -1/3*(1/pi*atan(ebar/3)-1));
% hold on
% % val2 = [.44 2.3 0]
% semilogx(ebar-1, 1./(ebar-1)+ val2(1)*(-2/pi*atan(ebar/val2(2) - 0*val2(3))+1))
% xlabel('ebar-1'), ylabel('nu'); 
% clf(figure(101))
% qplot(abs(val), (abs(val)-1./(ebar-1)-val2(1)*(-2/pi*atan(ebar/val2(2) - val2(3))+1))./abs(val)); 
% hold on
% f = fit(ebar', (abs(val)-1./(ebar-1))', 'smoothingspline',  'SmoothingParam', 0.9); 
% % plot(ebar, f(ebar)); 
% clf(figure(100))
% qplot(ebar, abs(val)-1./(ebar-1)-f(ebar)')
% %%
% f2=@(z)sum(abs((abs(val)-1./(ebar-1)-z(1)*(-2/pi*atan(ebar/z(2) - 0*z(3))+1))./abs(val)).^10); 
% val2 = fminsearch(f2, [.44, 2.3 1])
% % val2 = [.44 2.3 0]
% 
% 
% clf(figure(101))
% qplot(ebar, abs(val)-1./(ebar-1)-val2(1)*(-2/pi*atan(ebar/val2(2) - 0*val2(3))+1));  