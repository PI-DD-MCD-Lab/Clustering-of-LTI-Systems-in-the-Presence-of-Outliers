% tic
% m =cat(3,mdls{:}); m = permute(m, [3 1 2]); 
% 
% fits = zeros(size(m)); 
% loglik = zeros(size(m)); 
% for ii = 1:size(m,1)
%     for jj = 1:size(m,2)
%         m0 = m{ii,jj,1}; 
%         for kk = 1:size(m,3)
%             mk = m{ii,jj,kk}; 
%             try
%                 [fits(ii,jj,kk), loglik(ii,jj,kk)] = lennart_fit(m0,mk,100,0);
%             catch
%                 fits(ii,jj,kk) = 0;
%                 loglik(ii,jj,kk) = NaN; 
%             end
%         end
%     end
% end
% clear m sigs mdls
% toc
%       
f = cat(3, fits{:}); 
f = permute(f, [3 1 2]);
ll = cat(3, loglik{:}); 
ll = permute(ll, [3 1 2]);
kPSIS = cat(3, k_PSIS{:}); 
kPSIS = permute(kPSIS, [3 1 2]);
desc{7} = 'g regul'; 
desc{8} = 'blask'; 
%%      
% outlierProb outlierVarScale SNR
perm = [1 2 4 6 5 7 3 8 ];
perm = [perm([3 4 5 8])]; 
descLong = {'True Model', 'ML (Gaussian)', 'PM (gaussian)', 'PM (Confluent, VEM)', 'PM (Student''s t, VEM)', 'PM (Student''s t, EM)','bla'};
descLong = {'M0', 'ML', 'E', 'A', 'C', 'B', 'OLD', 'D'}; 
fits2 = f(:,:,perm);
loglik2 = ll(:,:,perm); 
kPSIS2 = kPSIS(:,:,perm); 
desc2 = desc(perm); 
descLong2 = descLong(perm); 
outlierVarScale2 = outlierVarScale(1:end);
outlierProb2 = outlierProb(2:end);
S1 = length(outlierVarScale2);
S2 = length(outlierProb2);
clf(figure(3))
iSNR = 3; 
yMin = [-10 60 85]; 
% yMin = [0 0 0]+1; 
meanfits = zeros(S1, S2, size(fits2, 3)); 
[ha, pos] = tight_subplot(S1,S2,[.03 .03],[.02 .04],[.05 .02]);
for ii = 1:S1
    
    for jj = 1:S2
%         subplot(S1,S2,jj+S2*(ii-1));
        axes(ha(jj+S2*(ii-1))); 
        incl = (par(1,:) == outlierProb2(jj)) & (par(2,:) == outlierVarScale2(ii)) & (par(3,:)==SNR(iSNR));
        boxplot(squeeze(fits2(incl,:,:))); 
        meanfits(ii,jj, :) = median(fits2(incl,:,:), 2); 
%         ylim([yMin(iSNR) 100]); 
        ylim([-5 100]); 
%         if ii == S1
        set(gca, 'xticklabel', descLong2); 
        set(gca, 'xticklabelrotation', 0); 
        nLower = squeeze(sum(fits2(incl,:,:)<yMin(iSNR))); 
        for kk = 1:length(nLower)
            text(kk, yMin(iSNR)+0.07*(100-yMin(iSNR)), sprintf('+%i', nLower(kk)));
        end
%         else
%             set(gca', 'xtick', []);
%         end
        if ii == S1
            xlabel(sprintf('d = %.2f', outlierProb2(jj)), 'Interpreter', 'tex'); 
        end
        if jj == 1
            ylabel(sprintf('r_{ol} = %.f', outlierVarScale2(ii)), 'Interpreter', 'tex');
        end
    end
end
set(gcf, 'position', [680         170        1091         928]); 

print -depsc2 batch_box_fit 


for jj=1:4
    mat2tex(meanfits(:,:,jj), 2, {'Method A', 'Method B', 'Method C', 'Method D'});
end
mm=permute(meanfits, [3 2 1]);
for jj=1:4
    mat2tex(mm(:,:,jj), 2, {'$r_\\text{ol} = 10$', '$r_\\text{ol} = 100$', ...
                                '$r_\\text{ol} = 1000$', '$r_\\text{ol} = 10000$', }); 
end
%%

m=squeeze(nanmedian(permute(fits2, [2 1 3]))); 
figure(5)
plot(m)
legend(descLong2, 'location', 'southeast')
% ylim([60 100]); 
xlabel('Parameter grid index');
ylabel('Model fit'); 
print -depsc2 grid_fit
%%
clf(figure(4))
iSNR = 3; 
% yMin = [0 75 90]; 
% yMin = [0 0 0]+1; 
[ha, pos] = tight_subplot(S1,S2,[.03 .03],[.02 .04],[.05 .02]);
for ii = 1:S1
    
    for jj = 1:S2
%         subplot(S1,S2,jj+S2*(ii-1));
        axes(ha(jj+S2*(ii-1))); 
        incl = (par(1,:) == outlierProb2(jj)) & (par(2,:) == outlierVarScale2(ii)) & (par(3,:)==SNR(iSNR));
        boxplot(squeeze(loglik2(incl,:,:))); 
        ylim([-5e3 1e3]); 
%         if ii == S1
        set(gca, 'xticklabel', descLong2); 
        set(gca, 'xticklabelrotation', 0); 
        nLower = squeeze(sum(loglik2(incl,:,:)<min(ylim))); 
        for kk = 1:length(nLower)
            text(kk, min(ylim)+0.07*(diff(ylim)), sprintf('+%i', nLower(kk)));
        end
%         else
%             set(gca', 'xtick', []);
%         end
        if ii == S1
            xlabel(sprintf('d = %.2f', outlierProb2(jj)), 'Interpreter', 'tex'); 
        end
        if jj == 1
            ylabel(sprintf('r_{ol} = %.f', outlierVarScale2(ii)), 'Interpreter', 'tex');
        end
    end
end
set(gcf, 'position', [680         170        1091         928]); 

print -depsc2 batch_box_loglik

%%

l=squeeze(nanmedian(permute(loglik2, [2 1 3]))); 
figure(6)
plot(l)
legend(descLong2, 'location', 'southeast')
% ylim([60 100]); 
xlabel('Parameter grid index');
ylabel('Log-likelihood of true parameters'); 
print -depsc2 grid_loglik


%%
%%
clf(figure(7))
iSNR = 3; 
% yMin = [0 75 90]; 
% yMin = [0 0 0]+1; 
[ha, pos] = tight_subplot(S1,S2,[.03 .03],[.02 .04],[.05 .02]);
for ii = 1:S1
    
    for jj = 1:S2
%         subplot(S1,S2,jj+S2*(ii-1));
        axes(ha(jj+S2*(ii-1))); 
        incl = (par(1,:) == outlierProb2(jj)) & (par(2,:) == outlierVarScale2(ii)) & (par(3,:)==SNR(iSNR));
        boxplot(squeeze(kPSIS2(incl,:,:))); 
        ylim([0 1]); 
        xlim([.5 2.5])
%         if ii == S1
        set(gca, 'xticklabel', descLong2); 
        set(gca, 'xticklabelrotation', 0); 
%         nLower = squeeze(sum(l(incl,:,:)<yMin(iSNR))); 
%         for kk = 1:length(nLower)
%             text(kk, yMin(iSNR)+0.07*(100-yMin(iSNR)), sprintf('(%i)', nLower(kk)));
%         end
%         else
%             set(gca', 'xtick', []);
%         end
        if ii == S1
            xlabel(sprintf('d = %.2f', outlierProb2(jj)), 'Interpreter', 'tex'); 
        end
        if jj == 1
            ylabel(sprintf('r_{ol} = %.f', outlierVarScale2(ii)), 'Interpreter', 'tex');
        end
    end
end
% set(gcf, 'position', [680         170        1091         928]); 
set(gcf,'Position', [680   170   564   928]);

print -depsc2 batch_box_kPSIS