
fits = {};
loglik=[]; 

% mdls = origmdls(cellfun(@isstable,origmdls(:,1)),:);

for i = 1:size(mdls,1)
    
    m0 = mdls{i,1};
    
    for j = 1:size(mdls,2)
        
        mk = mdls{i,j};
        [fits{i,j}, loglik(i,j)] = lennart_fit(m0,mk,100,0);
        
    end
end

% fits = fits(:,[1:4 6:end]);
%%

% desc = {'True model','Non-reg.','Gaussian', 'Var. t, TC kernel', 'EM t, TC kernel', 'Var. t, multi kernel', 'Var. t, multi inverse kernel'};
desc = {'True', 'LS non-regul.', 'LS regul', 'b regul', 'EM-t regul', 't regul'}; 
idx = [1 2 3 4 6 5]; 
% desc=descs;
f = cell2mat(fits); 
f=f(:,idx); 
desc = desc(idx); 
ll = loglik(:,idx);
% [f2,idx] = sort(f(:, 4)); 
sum(f<80)

% f = f(idx,:);14 
% f(idx, 3) = sort(f(idx, 3)); 
% f(idx, 2) = sort(f(idx, 2)); 
% figure(234)
% imagesc(f(idx, 2:end), [80 100])
% colorbar
% set(gca, 'XTick', 1:length(desc)-1, 'XTickLabel', desc(1,2:end), 'XTickLabelRotation', 23); 
% ylabel('Number of systems')
% title('All tests, sorted by fit')
% print -dpng -r100 color_tit


clf(figure(236))
boxplot(f(:, 3:end))
set(gca, 'xticklabel', desc(3:end)); 
% set(gca, 'xticklabelrotation', 10); 
% xlim([.5 3.5]);
ylim([80 100]); 
title('Model fit [%]'); 

% print -depsc2 fits-all

clf(figure(237))
cdfplotmat(f(:,3:end))
legend(desc(3:end),'location', 'northwest'); 
xlim([50 100])
%%
% h = [hypers{idx}]; 
% noiseStd = vertcat(noisepars{:,1}); 
% nu = vertcat(noisepars{:,2}); 
% nuEM = cellfun(@(x)x.UserData{2}, mdls(idx,5)); 
% sigma2EM = cellfun(@(x)x.UserData{3}, mdls(idx,5)); 
% if isempty(nu)
%     nu = 3*ones(size(h))';
% end
% clf(figure(235))
% title('Noise parameters'); 
% subplot(211)
% plot(([noiseStd(idx).^2, [h.sigma2]', nuEM./(nuEM-2).\sigma2EM, NaN*nu./(nu-2).\cellfun(@(x)get(x, 'noisevariance'), mdls(idx, 3))]));  
% ylabel('Scale')
% set(gca, 'yscale', 'log')
% legend('True', 'VB', 'EM', 'Gauss'); 
% subplot(212)
% % plot([[h(idx).nu]'])
% plot([ nu, [h(idx).nu]', nuEM]); 
% set(gca, 'yscale', 'log')
% legend('True', 'VB', 'EM');
% xlabel('Iteration');
% ylabel('DoF')
% linkallaxes(gcf); 


% figure(236)


% c=corrcoef(f);% c=bsxfun(@ldivide, diag(c)', bsxfun(@rdivide, c, diag(c))); 

% figure(238)
% imagesc((c(2:end, 2:end)))
% set(gca, 'XTickLabel', desc(1,2:end), 'XTickLabelRotation', 15);
% set(gca, 'YTickLabel', desc(1,2:end), 'YTickLabelRotation', 15);

% %%
% 
% clf(figure(235))
% 
% bin_edges  = [-100:10:100];
% 
% histogram(f(:,3),bin_edges)
% hold on
% histogram(f(:,4),bin_edges)
% % histogram(f(:,6),bin_edges)
% hold off
% xlabel('Fit')
% ylabel('Number of systems')
% legend(desc(1,3:4),'Location','northwest')
% title('Distribution of fit')
% print -depsc2 -r100 hist_tit

% %%
% 
% clf(figure(236))
% 
% med_idx = idx(round(end/2),3) + 16;
% 
% impidx = @(n) impulse(mdls{med_idx,n},40);
% 
% y1 = impidx(1);
% y2 = impidx(4);
% y3 = impidx(3);
% 
% plot(y1,'*-')
% hold on;
% plot(y2,'*-')
% xlim([0 41]);
% plot(y3,'*-')
% plot(xlim,[0 0],'k--')
% plot([30 30]+1,ylim,'k:')
% hold off
% ylabel('Impulse response')
% xlabel('Time')
% legend(desc(:,[1 4 3]))
% title('Impulse response comparison')
% print -depsc2 -r10 impulse_tit
%%
% ok = all(isfinite(ll(:,4:end)), 2); 
% figure(71)
% boxplot((-ll(ok,3:end)))
% set(gca, 'xticklabel', desc(3:end)); 
% set(gca, 'yscale', 'log'); 
% xlim([.5 5.5]); 
% ylim([1e2 1e15])
% % ylim([0 30]);
% title('Log-likelihood of true parameter')
% print -depsc2 logliks-all
% clf(figure(72))
% cdfplot(-ll(:,4)); 
% hold on, 
% cdfplot(-ll(:,5)); 
% hold on, 
% cdfplot(-ll(:,6)); 
% hold on, 
% cdfplot(-ll(:,7)); 
% legend(desc(4:end))
% xlim([1e2 1e15]); 
% set(gca, 'xscale', 'log')