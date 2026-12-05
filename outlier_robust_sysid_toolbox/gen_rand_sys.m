function g = gen_rand_sys(n_g,K,n_p,n_z);
% Generate a random system with n_p poles, n_z zeros
% Output n_g samples from the impulse response

gain = K*rand+1;
modulus = .95*rand(1,n_z);
phases = pi*(rand(1,n_z));
zeros_num_W = [modulus.*exp(1i*phases) modulus.*exp(-1i*phases)];
modulus = .92*rand(1,n_p);
phases = pi*(rand(1,n_p));
poles_den_W = [modulus.*exp(1i*phases) modulus.*exp(-1i*phases)];

%g = K*dimpulse(poly(zeros_num_W),poly(poles_den_W),n_g);
g = gain*dimpulse(poly(zeros_num_W),poly(poles_den_W),n_g);
