% y = x - a_i
% ai ~N(
rng(1); 
x = rand(3,1);
mu = randn(3,1); 
Sigma = eye(3)*.01;
nu = 3;

alpha = (nu+1)/2;
bet = 0.3; 

sigma2 = 1/1; 
% C = eye(3); 
% y = C*[mu-x]+[0;0;0]; 
% 
% q.a.mu = mu;
% q.a.Sigma = Sigma; 
% q.w.alpha = alpha;
% q.w.beta = bet; 
% q.w.k = 0; 
% for ii = 1:10
%     q.w.alpha = alpha + 3/2;
%     q.w.beta = bet; 
%     q.w.k = -trace(((q.a.mu - mu)*(q.a.mu - mu)' + q.a.Sigma)/Sigma)/2; 
%     [Ew, Elogw, Elog1mw] = Eskewbeta(q.w.alpha, q.w.beta, q.w.k); 
%     q.a.Sigma = inv(C'*C/sigma2 + inv(Sigma)*Ew); 
%     q.a.mu = q.a.Sigma * (Sigma\(Ew*mu) + C'*(y+C*x)/sigma2); 
% end
% q.a.mu - mu
% Ew
% [q.

%
x = -5:.025:5;
pg = exp(-x.^2/(2*sigma2))/sqrt(2*pi*sigma2); 
sigma2b = sigma2*(((gamma(alpha+1)*gamma(alpha+bet-1/2))/(gamma(alpha-1/2)*gamma(alpha+bet+1))))^(2/3); 
% sigma2b = sigma2/(7); 
pb = (gamma(alpha)*gamma(alpha+bet-1/2))/(gamma(alpha-1/2)*gamma(alpha+bet)*sqrt(2*pi*sigma2b))*hyp1f1g(alpha, alpha+bet, -x.^2/(2*sigma2b)); 
% sigma2t = sigma2*(2*alpha*sqrt(2*pi)/((2*alpha-1)^(3/2)*beta(alpha-1/2, 1)))^(2/3); 
sigma2t = sigma2 / sqrt(nu/(nu-2)); 
% sigma2t = sigma2/1.1; 
pt = gamma((nu+1)/2)/(sqrt(nu*pi*sigma2t)*gamma(nu/2))*(1+x.^2/(nu*sigma2t)).^(-(nu+1)/2); 

xl = logspace(-1, 2, 1e3); 
pgl = exp(-xl.^2/(2*sigma2))/sqrt(2*pi*sigma2); 
pbl = (gamma(alpha)*gamma(alpha+bet-1/2))/(gamma(alpha-1/2)*gamma(alpha+bet)*sqrt(2*pi*sigma2b))*hyp1f1g(alpha, alpha+bet, -xl.^2/(2*sigma2b)); 
ptl = gamma((nu+1)/2)/(sqrt(nu*pi*sigma2t)*gamma(nu/2))*(1+xl.^2/(nu*sigma2t)).^(-(nu+1)/2); 

% cb = 0.5 + (gamma(alpha)*gamma(alpha+bet-1/2))/(gamma(alpha-1/2)*gamma(alpha+bet)*sqrt(2*pi*sigma2b)) ...
%     .*x .* hyp2f2(0.5, alpha, 1.5, alpha+bet, -x.^2/(2*sigma2b)); 
cg = normcdf(x, 0, sqrt(sigma2));
ct = tcdf(x/sqrt(sigma2t), nu); 


CM = get(gca, 'ColorOrder');
CM = CM([1 2 4 5], :); 
CM(4,:) = CM(4,:)*.0; 
% trapz(
figure(711)
subplot(211)
hold on
plot(x, pg, '-','color', CM(1,:), 'linewidth', 2);
plot(x, pt, '--','color', CM(2,:), 'linewidth', 2);
plot(x, pb, ':','color', CM(3,:), 'linewidth', 2);
legend('Gaussian', 'Student''s t', 'G-confluent'); 
box on
%  x,pt, '--', x,pb, ':', 'linewidth', 2); 
ylim([min(pb), max(pt)]+[-0.05 0.05])
ylabel('p(e_k)'); 
subplot(212)
hold on
loglog(xl, pgl, '-','color', CM(1,:), 'linewidth', 2);
loglog(xl, ptl, '--','color', CM(2,:), 'linewidth', 2);
loglog(xl, pbl, ':','color', CM(3,:), 'linewidth', 2);
box on
ylabel('p(e_k)'); 
xlabel('e_k'); 
set(gca,'XScale', 'log')
set(gca,'YScale', 'log')
% semilogy(x, pg, '-', x,pb, '--', x,pt, ':', 'linewidth', 2); 
% ylim([min(pb), max(pg)]+[0 1])
% loglog(xl, pgl, '-', xl,ptl, '--', xl,pbl, ':', 'linewidth', 2);
ylim([1e-10, 1]) 
print -depsc2 margdist



% subplot(313)
% plot(x, [cg; cb; ct])