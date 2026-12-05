cpdf = @(x,a,b) gammac(a+.5).*gammac(a+b)./(gammac(a).*gammac(a+b+.5).*sqrt(2*pi*sigma2)) .* hyp1f1g(a+.5,a+b+.5, -(x).^2./(2*sigma2)); 
ccdf = @(x,a,b)  .5+x.*gammac(a+.5).*gammac(a+b)./(gammac(a).*gammac(a+b+.5).*sqrt(2*pi*sigma2)) ...
    .* hyp2f2(.5, a+.5,1.5,a+b+.5, -(x).^2./(2*sigma2));  

cspdf=@(x,s,a,b) 1/s*cpdf(x/s,a,b); 
tspdf=@(x,s,nu) 1/s*tpdf(x/s,nu); 

x = -100:.01:100;


nu = 1;
sigT = 1;

nuvec = logspace(0, 2,21); 
clear parOpt div
for ii = 1:length(nuvec)
    nu = nuvec(ii)
    f = @(s,a,b) trapz(x, cspdf(x,s,nu/2,b).*log(cspdf(x,s,nu/2,b)./tspdf(x,sigT,nu))); 

    % [v,div] = fminsearch(@(p)f(exp(p(1)),exp(p(2)), exp(p(3))), log([sigT, nu/2, 1]));
    % v = exp(v)



%     [v,div(ii)] = fminsearch(@(p)f(exp(p(1)),nu/2, exp(p(2))), log([sigT, 20]));
%     parOpt(ii,:) = [exp(v(1)), nu/2, exp(v(2))]; 

    [v,div(ii)] = fminsearch(@(p)f(exp(p(1)),nu/2, 50), log([sigT]));
    parOpt(ii,:) = [exp(v(1)), nu/2, 50]; 
    
end


%%
figure
subplot(211)
loglog(nuvec, parOpt(:,1))
subplot(212)
semilogx(nuvec, div)
% div
[~, km] = max(div)
figure, loglog(x,tspdf(x,sigT, nuvec(km)), '-', x, cspdf(x,parOpt(km,1),parOpt(km,2), parOpt(km,3)), '--','linewidth', 2);
% figure, plot(x,tspdf(x,sigT, nu), '-', x, cspdf(x,v(1),v(2), v(3)), '--','linewidth', 2);