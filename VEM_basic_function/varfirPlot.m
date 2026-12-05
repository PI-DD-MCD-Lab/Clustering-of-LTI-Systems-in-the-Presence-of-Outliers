    figure(56+figDelta)
    if clearFigs, clf(gcf), end;
    hold on
%     clf(figure(56+figDelta))
%     subplot(5,1, 1:3); 
    elbo_histT = elbo_hist';
    len = numel(elbo_hist); 

    plot((1:len)/(1+iterVarMax), N\elbo_histT(:))
%     hold on
%     plot(1+iterVarMax:iterVarMax+1:(iterVarMax+1)*iterMax, ...
%         N\elbo_histT(1+iterVarMax:iterVarMax+1:(iterVarMax+1)*iterMax), 'ko')
    xlabel('Iteration');
    ylabel('Normalized ELBO'); 
    
    title(sprintf('Final kPSIS: %.4g', k_PSIS)); 
    
    
    std3 = sqrt(diag(param_k.theta.cholcov*param_k.theta.cholcov')); 
    std2 = sqrt(diag(getcov(m2))); 
    std4 = sqrt(diag(inv(Pst'*Pst))); 
    
    gauss = getpvec(m2);
    truth = impulse(m0, n-1+nk); truth=truth(nk+1:end); 
    student = param_k.theta.mu; 
    
    gaussFit = 100*(1-sqrt(sum((gauss-truth).^2)/sum(truth.^2))); 
    studentFit = 100*(1-sqrt(sum((student-truth).^2)/sum(truth.^2))); 
    giulioFit = 100*(1-sqrt(sum((g_st-truth).^2)/sum(truth.^2))); 
    figure(66+figDelta)
    if clearFigs, clf(gcf), end;
    hold on;
    plot(nk:nk+n-1, gauss, 'go'); 
    plot(nk:nk+n-1, student, 'r+'); 
    plot(nk:nk+n-1, g_st, 'b*'); 
    plot(nk:nk+n-1,truth, 'kx'); 
    
%     plot(nk:nk+n-1,param_k.theta.mu+std3*2, 'r.');
%     plot(nk:nk+n-1,param_k.theta.mu-std3*2, 'r.');
%     plot(nk:nk+n-1,g_st+std4*2, 'b.');
%     plot(nk:nk+n-1,g_st-std4*2, 'b.');
%     plot(nk:nk+n-1,getpvec(m2)+std2*2, 'g.');  
%     plot(nk:nk+n-1,getpvec(m2)-std2*2, 'g.');
    
    tmp = horzcat(param_hist{:,1});
    tmp = [tmp.theta]; 
%     plot([tmp.mu]); 
    xlabel('Iteration');
    title('Impulse response')
    legend(sprintf('Gaussian, fit: %.3f', gaussFit), sprintf('Student''s t, fit: %.3f', studentFit), sprintf('Giulio: Student''s t, fit: %.3f', giulioFit), 'True'); 
    shg
    
    figure(76+figDelta)
    if clearFigs, clf(gcf), end;
    hold on
    title('Hyperparameter values')
    fn = [{'sigma2', 'nu'}, mat2cell(hyper_k.kernel.alphanames, ones(length(hyper_k.alpha),1))'];
    hyph = [hyper_hist{:}]'; 
    nuvals = [hyper_0.nu; [hyph.nu]']; 
    sigma2vals = ([hyper_0.sigma2; [hyph.sigma2]']);
    tmp = [hyper_0.alpha; vertcat(hyph.alpha)]; 
    hypervals = [sigma2vals, nuvals, tmp]; 
    if size(tmp, 2)<=5
    %     hypervals = [struct2array(hyper_0); reshape(struct2array([hyper_hist{:}]'), length(struct2array(hyper_k)), iterMax)'];
        for ii = 1:length(fn)
            subplot(length(fn), 1, ii); 
            hold on
            plot(0:iterMax, hypervals(:, ii)); 
            ylabel(fn{ii}); 
        end
        xlabel('Iteration');
        shg
    else
        nHyperPlots = 5; 
        k = floor(size(tmp,2)/nHyperPlots); 
        for ii = 1:2
            subplot(2+nHyperPlots, 1, ii); 
            hold on
            plot(0:iterMax, hypervals(:, ii)); 
            ylabel(fn{ii}); 
        end
        for ii = 0:nHyperPlots-1
            subplot(2+nHyperPlots, 1, ii+3); 
            hold on
            final = (ii+1)*k*(ii~=nHyperPlots-1) + size(tmp,2)*(ii==nHyperPlots-1); 
            plot(0:iterMax, tmp(:, 1+ii*k:final)); 
            ylabel(sprintf('hyper %i-%i',1+ii*k,final)); 
        end
    end
    
    
%     clf(figure(86))
%     imagesc(param_k.theta.cholcov*param_k.theta.cholcov');
%     title('theta covariance matrix'); 
%     shg