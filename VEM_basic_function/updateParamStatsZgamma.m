function param = updateParamStatsZgamma(param)

    param.stats.EZ = param.z.a ./ param.z.b; % [N|1]
    param.stats.EsumZ = sum(param.stats.EZ); %[1|1]
    param.stats.EsumlogZ = sum( psi(param.z.a) - log(param.z.b)); % [1|1]
    param.stats.entropyZ = N*param.z.a - sum(log(param.z.b)) ...
        + N*gammaln(param.z.a) + N*(1-param.z.a)*psi(param.z.a);  % E -log q(z) [1|1]