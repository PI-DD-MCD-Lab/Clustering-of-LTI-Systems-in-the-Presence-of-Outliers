
a=8;b=5;
PG = randn(a*b, a*b); PG=PG*PG';
PB = randn(b,b); PB=PB*PB'; 
% ind = zeros(a^2, b^2,2);
ii = kron(reshape(1:a*b, a, b), ones(a,b)); 
ij = kron(ones(a,b), reshape(1:a*b, a, b)); 
ind = a*b*(ii-1)+ij; 
    
V=reshape(PG(ind)*PB(:), a,a)

% ki = ones(a*b, 1)*(1:a*b); 
% kj = ki'; 
% clf(figure(2))
% hold on
% for m = 1:a*b
%     for n = 1:a*b
%     plot([ii(m,n) ki(m,n)], [ij(m,n), kj(m,n)], '-o'); 
%     end
% end