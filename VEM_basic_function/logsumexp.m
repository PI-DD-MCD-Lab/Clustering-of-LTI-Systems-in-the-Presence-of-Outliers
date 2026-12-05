function S = logsumexp(L, dir)
if nargin<2
    dir = find(size(L)~=1, 1);
    dir(isempty(dir)) = 1;
end

M = max(L);

S = M + log(sum(exp(bsxfun(@minus, L, M)), dir)); 