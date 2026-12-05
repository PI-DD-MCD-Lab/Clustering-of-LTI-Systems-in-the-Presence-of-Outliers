% function [param_k, hyper_k, mdls, descs, lambda] = Variational_EM_Chen(y,u,pars)
clc,clear
load('Phi.mat')
load('y.mat')
[thRob, statsRobust] = robustfit(Phi, y, 'cauchy', 2.4, 0); 
[param_k] = Variational_EM_Chen(Phi,y);



