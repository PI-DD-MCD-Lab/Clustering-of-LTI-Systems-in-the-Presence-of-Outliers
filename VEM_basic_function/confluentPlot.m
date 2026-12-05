a=1;b=.03;
ep = 1e-2; 
av = .1:.4:1.4; 
% x= ep/2:ep:1;
mu = 0; sigma2 = 1;
cpdf = @(x,a,b) gammac(a+.5).*gammac(a+b)./(gammac(a).*gammac(a+b+.5).*sqrt(2*pi*sigma2)) .* hyp1f1g(a+.5,a+b+.5, -(x-mu).^2./(2*sigma2)); 
ccdf = @(x,a,b)  .5+x.*gammac(a+.5).*gammac(a+b)./(gammac(a).*gammac(a+b+.5).*sqrt(2*pi*sigma2)) ...
    .* hyp2f2(.5, a+.5,1.5,a+b+.5, -(x-mu).^2./(2*sigma2));  
x = -10:ep:10; 
xl = logspace(-1, 2, 100);
clf(figure(1))
CM = get(gca, 'ColorOrder');
CM = CM([1 2 4 5], :); 
CM(4,:) = CM(4,:)*.0; 
CM = [CM;CM*.5;CM*.3]; 
ls = {'-', '--', ':', '-.'};
lw = 2; 
hold on
for ii = 1:length(av)
    a = av(ii);
    subplot(211)
    plot(x, cpdf(x,a,b), 'color', CM(ii,:), 'linestyle', ls{ii}, 'linewidth', lw)
    hold on
    subplot(212)
    loglog(xl, cpdf(xl,a,b), 'color', CM(ii,:),'linestyle', ls{ii}, 'linewidth', lw)
    xlim([1e-1 1e2])
    hold on
end
subplot(211)
legend(arrayfun(@(x)sprintf('a = %.2g',x), av, 'un',0)); 
subplot(212)
xlabel('x'); 
print -depsc2 pdf_grid_a


clf(figure(2))
bv=[0.01 0.03 0.1 0.3];
a = 1; 
hold on
for ii = 1:length(bv)
    b = bv(ii);
    subplot(211)
    plot(x, cpdf(x,a,b), 'color', CM(ii,:), 'linestyle', ls{ii}, 'linewidth', lw)
    hold on
    subplot(212)
    loglog(xl, cpdf(xl,a,b), 'color', CM(ii,:), 'linestyle', ls{ii}, 'linewidth', lw)
    xlim([1e-1 1e2])
    hold on
end
subplot(211)
legend(arrayfun(@(x)sprintf('b = %.2g',x), bv, 'un',0)); 
subplot(212)
xlabel('x'); 
print -depsc2 pdf_grid_b
%%

b=.1;
av = .1:.4:1.4; 

clf(figure(30))
hold on
for ii = 1:length(av)
    subplot(211)
    a = av(ii); 
    loglog(xl, cpdf(xl,a,b), 'color', CM(ii,:),'linestyle', ls{ii}, 'linewidth', lw)
    xlim([1e-1 1e2])
    hold on
end
subplot(211)
legend(arrayfun(@(x)sprintf('a = %.2g',x), av, 'un',0), 'location', 'southwest'); 
ylabel('C(e_k|0,1,a,b)')

bv=[0.01 0.03 0.1 0.3];
a = 1; 
for ii = 1:length(bv)
    b = bv(ii);
    subplot(212)
    loglog(xl, cpdf(xl,a,b), 'color', CM(ii,:), 'linestyle', ls{ii}, 'linewidth', lw)
    xlim([1e-1 1e2])
    hold on
end
xlabel('e_k');
ylabel('C(e_k|0,1,a,b)')
subplot(212)
legend(arrayfun(@(x)sprintf('b = %.2g',x), bv, 'un',0), 'location', 'southwest'); 
print -depsc2 logpdf_grid_ab


%%
d =0.01;
rv = logspace(1,4,4); 

gmpdf=@(x,r,d)(1-d)*normpdf(x,0, 1) + d*normpdf(x,0,sqrt(r)); 
clf(figure(30))
hold on
for ii = 1:length(rv)
    subplot(211)
    a = av(ii); 
    loglog(xl, gmpdf(xl, rv(ii), d), 'color', CM(ii,:),'linestyle', ls{ii}, 'linewidth', lw)
    xlim([1e-1 1e2])
    hold on
end
subplot(211)
legend(arrayfun(@(x)sprintf('r_{ol} = %i',x), rv, 'un',0), 'location', 'southwest'); 
% ylabel('C(e_k|0,1,a,b)')
ylim([1e-10 1e0]) 

dv =[.01 .05 .1];
r = 1000; 
for ii = 1:length(dv)
    subplot(212)
    a = av(ii); 
    loglog(xl, gmpdf(xl, r, dv(ii)), 'color', CM(ii,:),'linestyle', ls{ii}, 'linewidth', lw)
    xlim([1e-1 1e2])
    hold on
end
xlabel('e_k');
% ylabel('C(e_k|0,1,a,b)')
subplot(212)
legend(arrayfun(@(x)sprintf('d = %.2g',x), dv, 'un',0), 'location', 'southwest'); 
ylim([1e-10 1e0]) 
print -depsc2 logpdf_grid_rd



%%
clf(figure(3))
clear ax
xl=-2;bv=.001:.001:.3; 
av = .1:.4:1.5; 

d = 1./(4*(av)); 
for ii = 1:length(av)
    a = av(ii); 
    ax(ii)=semilogy(bv, [2*ccdf(xl, a,bv)-2*normcdf(xl)], '-', 'color', CM(ii,:)); 
    hold on
%     plot( bv,d(ii)*bv, '--', 'color', CM(ii,:));
    xlabel('b'); 
end
% ylim([0 .1]); 
ylabel('p_{confluent}(|x|>2) - p_{gauss}(|x|>2)'); 
legend(ax, arrayfun(@(x)sprintf('a = %.2g',x), av, 'un',0), 'Location', 'Southeast'); 

print -depsc2 tail_grid_a
%%
clf(figure(4))
clear ax
xl=-2;bv=[.01 .03 .1 .3]; 
av=.01:.01:5;
for ii = 1:length(bv)
    b = bv(ii); 
    ax(ii)=semilogy(av, [2*ccdf(xl, av,b)-2*normcdf(xl)], '-', 'color', CM(ii,:)); 
    hold on
%     plot( bv,2*d(ia)*bv, '--', 'color', CM(ia,:));
end
xlabel('a'); 
ylabel('p_{confluent}(|x|>2) - p_{gauss}(|x|>2)'); 
legend(ax, arrayfun(@(x)sprintf('b = %.2g',x), bv, 'un',0), 'Location', 'NorthEast'); 
print -depsc2 tail_grid_b
% legend('p_{confluent}(|x|>2) - p_{gauss}(|x|>2)','linear approximation b/(2 a^2)', 'Location', 'Southeast'); 


%%
x = -10:ep:10; 
xl = ep*10:ep:100; 

clf(figure(5))
CM = get(gca, 'ColorOrder');
CM = CM([1 2 4 5], :); 
CM(4,:) = CM(4,:)*.0; 
CM = [CM;CM*.5;CM*.3]; 
av = .2:.4:1.5;  
b = .1; 
% av = .25:.25:1.4; 
hold on
for ii = 1:length(av)
    a = av(ii);
    subplot(211)
    plot(x, cpdf(x,a,b), 'color', CM(ii,:))
    hold on
    subplot(212)
    loglog(xl, cpdf(xl,a,b), 'color', CM(ii,:))
    hold on
end
subplot(211)
legend(arrayfun(@(x)sprintf('a = %.2g',x), av, 'un',0)); 
subplot(212)
xlabel('x'); 
print -depsc2 pdf_grid_a


clf(figure(6))
bv=[0.01 0.03 0.1 0.3];
% bv=logspace(-1,2,5); 
a = 1; 
hold on
for ii = 1:length(bv)
    b = bv(ii);
    subplot(211)
    sigscale = sqrt((a+b-1)/(a-1)); 
    sigscale = 1; 
    plot(x, sigscale*cpdf(x*sigscale,a,b), 'color', CM(ii,:))
    hold on
    subplot(212)
    loglog(xl, sigscale*cpdf(sigscale*xl,a,b), 'color', CM(ii,:))
    hold on
end
subplot(211)
legend(arrayfun(@(x)sprintf('b = %.2g',x), bv, 'un',0)); 
subplot(212)
xlabel('x'); 
print -depsc2 pdf_grid_b

%%
clf(figure(7))
bv=.2:.4:1.5;bv = bv*2; 
% bv = .5:.5:2; 
% bv=logspace(-1,2,5); 
% a = 1; 
hold on
for ii = 1:length(bv)
    nu = bv(ii);
    subplot(211) 
    sigscale = 1; 
    plot(x, tpdf(x,nu), 'color', CM(ii,:))
    hold on
    subplot(212)
    loglog(xl, tpdf(xl,nu), 'color', CM(ii,:))
    hold on
end
subplot(211)
legend(arrayfun(@(x)sprintf('nu = %.2g',x), bv, 'un',0)); 
subplot(212)
xlabel('x'); 
print -depsc2 pdf_grid_nu
