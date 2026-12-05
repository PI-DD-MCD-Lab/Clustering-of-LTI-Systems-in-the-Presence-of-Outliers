function param = updateParamStatsTheta(param, y, Phi)
%update the (oversufficient) statistics.

cholcovAndMu = [param.theta.cholcov param.theta.mu]; 
[N, n] = size(Phi); 

param.stats.EthetaSq = cholcovAndMu*cholcovAndMu'; % E theta theta' [n|n]
param.stats.EphithetaSq = (Phi*param.theta.mu).^2 + sum((Phi*param.theta.cholcov).^2, 2); % E (Phi_i theta)^2 [N|1]
param.stats.entropyTheta = n/2 * (1+log(2*pi)) - sum(log(abs(diag(param.theta.cholprec))));  % E log p(theta) [1|1]