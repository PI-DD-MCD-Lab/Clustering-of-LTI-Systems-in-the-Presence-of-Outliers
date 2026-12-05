
%sys = make_sys(10000); 
sys = make_sys(1); 
scale = 1;
dof = 3;  

N = 500;
pars.Ts = 1; 
pars.N = N; 
pars.doPlot = false; 

pars2=pars; 
pars2.lambda_min = 0.5;
mdls = {};
desc = {};

for ii = 1:numel(sys)
    
    m0 = idtf(sys{ii});
    
    u = randn(N,1);
    e = scale*trnd(dof, N, 1);
    
    y = lsim(m0,u,0:numel(u)-1) + e;
    
    [tm, td] = firtest(y,u,m0, pars);
    [tm2, td2] = firtest(y,u,m0, pars2);
    
     mdls(ii,:) = [tm, tm2(4:end)];
     desc(ii,:) = [td, td2(4:end)];
     if mod(ii, 100)==0
        save(sprintf('results-%s.mat', datestr(clock, 'yy-mm-dd_HH')), 'mdls', 'desc'); 
     end
end