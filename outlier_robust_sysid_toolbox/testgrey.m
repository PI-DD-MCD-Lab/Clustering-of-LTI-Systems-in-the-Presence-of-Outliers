function [A,B,C,D,K,x0] = testgrey(par,T, aux)
A = [par(1) 1; 0 par(2)]; 
B = [0;par(3)];
C = [1 0];
D = 0;
K = [0;0];
x0 = [0;0];