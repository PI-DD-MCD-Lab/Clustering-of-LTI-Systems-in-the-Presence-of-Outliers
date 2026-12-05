
fits = {};


mdls = origmdls(cellfun(@isstable,origmdls(:,1)),:);

for i = 1:size(mdls,1)
    
    m0 = mdls{i,1};
%     fits{i,1}r  = lennart_fit(m0,m0);
    
    for j = 1:size(mdls,2)
        
        mk = mdls{i,j};
        fits{i,j} = lennart_fit(m0,mk);
        
    end
end

fits = fits(:,[1:4 6:end]);
%%

desc = {'True model','Non-reg.','R_{SITB}','EM','EM R_{SITB}','EM \lambda_C', 'EM R_{SITB} \lambda_C', 'EM R_{SITB} \lambda_{}'};

figure(234)
f = cell2mat(fits); 

[f2,idx] = sort(f); 
imagesc(f2(:,2:end), [-50 100])
colorbar
set(gca, 'XTickLabel', desc(1,2:end), 'XTickLabelRotation', 23); 
ylabel('Number of systems')
title('All tests, sorted by fit')
print -dpng -r100 color_tit

c=corrcoef(f);% c=bsxfun(@ldivide, diag(c)', bsxfun(@rdivide, c, diag(c))); 

% figure(238)
% imagesc((c(2:end, 2:end)))
% set(gca, 'XTickLabel', desc(1,2:end), 'XTickLabelRotation', 15);
% set(gca, 'YTickLabel', desc(1,2:end), 'YTickLabelRotation', 15);

%%

clf(figure(235))

bin_edges  = [-100:10:100];

histogram(f(:,3),bin_edges)
hold on
histogram(f(:,4),bin_edges)
% histogram(f(:,6),bin_edges)
hold off
xlabel('Fit')
ylabel('Number of systems')
legend(desc(1,3:4),'Location','northwest')
title('Distribution of fit')
print -depsc2 -r100 hist_tit

%%

clf(figure(236))

med_idx = idx(round(end/2),3) + 16;

impidx = @(n) impulse(mdls{med_idx,n},40);

y1 = impidx(1);
y2 = impidx(4);
y3 = impidx(3);

plot(y1,'*-')
hold on;
plot(y2,'*-')
xlim([0 41]);
plot(y3,'*-')
plot(xlim,[0 0],'k--')
plot([30 30]+1,ylim,'k:')
hold off
ylabel('Impulse response')
xlabel('Time')
legend(desc(:,[1 4 3]))
title('Impulse response comparison')
print -depsc2 -r10 impulse_tit