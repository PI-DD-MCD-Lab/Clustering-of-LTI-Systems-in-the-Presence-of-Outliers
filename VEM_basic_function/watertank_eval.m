load water_tank_data_paper
addpath outlier_robust_sysid_toolbox

nb = 50;
pars.nb = nb; 
pars.Ts = 1; 
pars.nk = 1; 
pars.kerName = 'TC'; 
pars.tol = 1e-7; 
pars.nKers = 20; 
pars.noiseType = 't'; 

% nk_virt = 0;
% y=y(1:end-nk_virt);
% u=u(1+nk_virt:end); 
% y=y-mean(y(1:500)); 
% u=u-mean(u(1:500)); 

u = u - median(u); 
u = u/mad(u);
% R=1:1000; R=R';
% K =robustfit(R,y, 'cauchy'); 
% y = y - K(1) - K(2)*R; 
y = y - median(y); 
y = y/mad(y); 

d = iddata(y, u, 1);
de = d(501:end);
dv = d(1:500); 

[g_st, Pst, nuhat, sigma_ls, hp] = reg_sysid_student(de.y,de.u,nb); 

% pars2 = pars; pars2.initThetaMu = g_st; pars2.initThetaCov = Pst; pars2.initSigma2 = sigma_ls/100; 
[param, hyper, mdls, descs] = varfir5(de.y, de.u, pars); 
% [param, hyper, mdls2, descs] = varfir5(de.y, de.u, pars2); 
%%
figure
% compare(dv, mdls{4},  idtf(g_st', 1, 1),compareOptions('initialcondition', 'z'));
compare(dv, mdls{4},  idtf(g_st', 1, 1));
% [yh, fit] = compare(dv, mdls{4}, idtf(g_st', 1, 1),compareOptions('initialcondition', 'z'))
[yh, fit] = compare(dv, mdls{4}, idtf(g_st', 1, 1))
legend('True response', ['variational, ' pars.kerName ' kernel, ' pars.noiseType ' noise'],  'EM, TC kernel, t noise'); 