
% function L = Ldc(alpha, n)
% L = inv(Cdc(alpha, n));
% end


function L = Ldc(alpha,n) 
id = 1:n; 
L =  exp(alpha(1)/2) .* (id>=id') .* alpha(2).^(id'/2) ...
    .* (alpha(3)).^abs(id'-id) .* sqrt(1-alpha(3).^2).^(id<n); 
% L = L'; 
end