function [mdlsOut, time, sigs, fits, loglik, k_PSIS] = batch_run2(numTests, outlierProb, outlierVarScale, SNR, trueNoiseType, doPlot)


if nargin < 1
    outlierProb = 0.05; 
    outlierVarScale = 10000;
    numTests = 5%100; 
    SNR = 100;
    trueNoiseType = 'GM';
    rng('default');
    doPlot = true; 
end
doPlot = doPlot & usejava('desktop'); 
    
% numer


makeNew = false; 

if makeNew || ~exist('generatedSystems3.mat')
    rng(2); 
    sys = make_sys3(2000);
    sys = reshape(sys, [1000, 2]); 
    save('generatedSystems3.mat', 'sys'); 
else
    load('generatedSystems3.mat'); 
    sys = sys(1:numTests, :); 
    
end

% SNR = 1000;  


% noiseType = 'T';
% dof = 1;
% outlierProb = 0.05; 
% outlierVarScale = 10000; 
% outlierVarScale = 10000;


%%
now = datestr(clock, 'yy-mm-dd_HH-MM-SS');

N = 200; 
n = 100;
pars = struct; 

pars.Ts = 1; 
pars.N = N; 
pars.na = 0; 
pars.nb = n; 
pars.doPlot = false; 
pars.iterMax = 500; 
pars.tol = 1e-5;
pars.iterMin = 50; 
pars.noiseType = 'b'; 

pars1=pars; pars1.kerName = 'TC'; 
pars2=pars; pars2.kerName = 'multi';
pars4=pars1; pars4.noiseType = 't'; 
pars5=pars1; pars5.noiseType = 'g'; 
% pars3=pars; pars3.kerName = 'multiinv';
mdls = {};
descs = {};
hypers = {}; 
noisepars = {}; 
time=[]; 
if doPlot
    h = waitbar(0, 'Running...'); 
    clcl = onCleanup(@()delete(h));
end
t0=tic; 
for ii = 1:numTests
    if doPlot
        waitbar((ii-1)/numTests, h, sprintf('Running... Iteration %i out of %i. Rem. time: %.1f min', ii,numTests, (numTests-ii-1)/(ii-1) * toc(t0) / 60)); 
    end
    if nargin < 1
        rng(ii+500); 
    end
%     SNR = .1 + .3*rand; 
%     dof = randi([3 5]); 
    
    m0 = (sys{ii, 1}); 
    
    mU = (sys{ii, 2});
    
    assert(isstable(m0)); 
    assert(isstable(mU)); 
    u = randn(N*2, 1); 
%     u = lsim(mU, randn(N,1), 0:N-1);
    
    y0 = lsim(m0, u, 0:2*N-1);
    u = u(N+1:end);  
    y0 = y0(N+1:end); 
    
    % pick the correct noise scale for Student's t to match 
    % var(y0)/var(e) = SNR; 
    if strcmpi(trueNoiseType, 'T')
        e = trnd(dof, N, 1);
        noisepars{ii, 2} = dof; 
        scale = sqrt(var(y0)/(var(e)*SNR)); 
    elseif strcmpi(trueNoiseType, 'GM')
        outliers = (rand(N, 1) < outlierProb); 
        e = randn(N, 1); 
        scale = sqrt(var(y0)/(var(e)*SNR)); 
        e(outliers) = e(outliers)*sqrt(outlierVarScale); 
        noisepars{ii, 3} = outlierProb; 
        noisepars{ii, 4} = outlierVarScale;
        noisepars{ii, 5} = outliers; 
    else 
        error('Unspecified noise type'); 
    end
    noisepars{ii, 1} = scale; 
    e = scale * e;
    
    pars1.m0 = m0;  
    y = y0 + e;
%     try
        %t1=tic; 
        %[paramii, hyperii, mdl1, descii] = varfir5(y,u, pars1);
        %time(ii,1)=toc(t1);
        t1=tic; 
        [paramii, hyperii, mdl4, ~] = varfir5(y,u, pars4);
        time(ii,2)=toc(t1);
%         mdls(ii,:) = [mdl1, mdl4(4)]; 
        [paramii, hyperii, mdl5, ~] = varfir5(y,u, pars5);
        time(ii,2)=toc(t1);
        mdls(ii,:) = [mdl1, mdl4(4), mdl5(4)]; 
%     catch
%         mdls(ii,:) = cell(1,7); 
%     end


%     t1=tic; 
%     [paramii, hyperii, mdl2, ~] = varfir5(y,u, pars2);
%     time(ii,2)=toc(t1);
%     t1=tic; 
%     [paramii, hyperii, mdl3, ~] = varfir5(y,u, pars3);
%     time(ii,3)=toc(t1);
% %     
%      mdls(ii,:) = [mdl1, mdl2(4)]; %#ok<SAGROW>
%      descs(ii,:) = [descii, {'multi'}]; %#ok<SAGROW>
    descs(ii,:) = {'True', 'LS non-regul.', 'LS regul', 'b regul', 't regul', 'EM-t regul', 'g regul'}; 
%      hypers{ii} = hyperii; %#ok<SAGROW>
    sigs{ii} = struct('y', y, 'y0',y0,'u',u,'e',e);
     
    m0 = mdls{ii,1}; 
    for kk = 1:length(mdls(ii,:))
        mk = mdls{ii,kk}; 
        try
            k_PSIS(ii,kk) = mk.UserData{6};
        catch
            k_PSIS(ii,kk) = 1;
        end
        try
            [fits(ii,kk), loglik(ii,kk)] = lennart_fit(m0,mk,100,0);
        catch
            fits(ii,kk) = 0;
            loglik(ii,kk) = NaN; 
        end
    end
     
     
     
     if mod(ii, 10)==0 && nargout == 0
        save(sprintf('out/results-%s.mat', now), 'mdls', 'descs', 'fits','loglik', 'noisepars', 'time', 'sigs', 'N', 'n', 'SNR'); 
     end
end
toc(t0)

if nargout == 0 && doPlot
    evaluateRuns2;
else 
    mdlsOut = mdls; 
end