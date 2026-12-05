function param = updateParamStatsZgaussian(param)

param.stats.EZ = ones(N,1);
param.stats.EsumZ = sum(param.stats.EZ); 
param.stats.entropyZ = 0; 