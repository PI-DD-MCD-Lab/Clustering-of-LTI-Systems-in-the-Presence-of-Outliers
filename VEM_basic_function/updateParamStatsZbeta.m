function  param = updateParamStatsZbeta(param)

[EZ, ElogZ, Elog1mZ, logNormConst] = Eskewbeta(param.z.a, param.z.b, param.z.k); 
param.stats.EZ = EZ;
param.stats.EsumZ = sum(param.stats.EZ); %[1|1]
param.stats.EsumlogZ = sum(ElogZ); % [1|1]
param.stats.Esumlog1mZ = sum(Elog1mZ); % [1|1]
param.stats.entropyZ = -sum((param.z.a-1) .* ElogZ + (param.z.b-1) .* Elog1mZ + param.z.k .* EZ - logNormConst);  % E -log q(z) [1|1]