
function C = multiKerHelper(alpha, n, multiKernelChols)
nKers =size(multiKernelChols,3); 
C = reshape(permute(bsxfun(@times, reshape(sqrt(alpha),[1 1 nKers]), multiKernelChols), [2 1 3]), [n n*nKers])'; 
C = triu(qr(C));% qr correction
C = C(1:n, 1:n); % remove zeros which are unnecessary 
end