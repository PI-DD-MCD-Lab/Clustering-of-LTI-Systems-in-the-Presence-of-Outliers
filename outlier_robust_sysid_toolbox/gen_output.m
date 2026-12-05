function y = gen_output(g,U,SNR,prob,var_outlier)

N = size(U,1);
y = U*g;
sigma_nominal = var(y)/SNR;
sigma_outlier = sigma_nominal*var_outlier; 

e = sqrt(sigma_nominal)*randn(N,1);

for k = 1:N
    p = rand;
    if p < prob
        e(k) = sqrt(sigma_outlier)*randn;
    end
end

y = y + e;