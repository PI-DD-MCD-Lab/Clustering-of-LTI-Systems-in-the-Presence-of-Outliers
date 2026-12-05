function [fun_nu_neg] = marglik_nu(hp, params,N,T,d)
 
sum_temp  = 0;
sum_log_temp  = 0;
for i=1:N
    for t=1:T-d
        sum_temp = sum_temp + params.z_it.alpha_it_mat(i,t)/params.z_it.beta_it_mat(i,t);
        sum_log_temp = sum_log_temp + psi(params.z_it.alpha_it_mat(i,t))- log(params.z_it.beta_it_mat(i,t));
    end
end

fun_nu = (hp/2 -1)*sum_log_temp - hp/2*sum_temp + N*(T-d)*(hp/2*log(hp/2)-log(gamma(hp/2)));
fun_nu_neg = - fun_nu;      
end