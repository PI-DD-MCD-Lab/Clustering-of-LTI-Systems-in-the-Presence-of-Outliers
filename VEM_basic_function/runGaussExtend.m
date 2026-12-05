%load('out/batchResults-18-10-02_14-36-12.mat')
load('batchResults-18-10-02_14-36-12.mat')
load('generatedSystems3.mat'); 
sys = sys(1:length(sigs{1}), :); 


now = datestr(clock, 'yy-mm-dd_HH-MM-SS');
% pool = gcp('nocreate');
% if isempty(pool)
%      pool = parpool([2 20]); 
% end

N = 200; 
n = 100;
nSim = length(sigs{1}); 
tmp=tic;
for iPar = 1:length(sigs)
    for iSim = 1:nSim
        
        m0 = sys{iSim, 1};
        d = iddata(sigs{iPar}{iSim}.y,sigs{iPar}{iSim}.u, 1); 
        tic
        mk = rfir_vsigma_diffnb_newhessian_newf(d,n, 'TC'); 
%         thetahat = 10 + zeros(1,n) + sum(sigs{iPar}{iSim}.y + sigs{iPar}{iSim}.u); 
%         mk = idtf(thetahat, [1 zeros(1,length(thetahat)-2)], 1); 
        t = toc; 
        
        try
            [fitG, loglikG] = lennart_fit(m0,mk,100,0);
        catch
            fitG = 0;
            loglikG = NaN; 
        end
        
        fits{iPar}(iSim, 8) = fitG; 
        loglik{iPar}(iSim, 8) = loglikG; 
        k_PSIS{iPar}(iSim, 8) = 1; 
        time{iPar}(iSim, 3) = t; 
    end
    disp(iPar); 
end
toc(tmp)
desc = {'True', 'LS non-regul.', 'LS regul', 'b regul', 'EM-t regul', 't regul', 'g regul'}; 
mdls = [];
save('-v7.3', sprintf('out/batchResults-%s.mat', now), 'mdls', 'time', 'sigs', 'fits', 'loglik', 'k_PSIS', 'par', 'desc', 'outlierProb','SNR','outlierVarScale','numTests'); 
% delete(pool); 
