
function [val, grad, hess] = alphaTargetMultiInv(multiKernels,multiKernelChols,EthetaSq, alpha,n)
nKers = size(multiKernels,3); 

REthetaSq = mtimes3(multiKernels, EthetaSq); % R_j EthetaSq
C = triu(qr(reshape(permute(bsxfun(@times, reshape(sqrt(alpha),[1 1 nKers]), multiKernelChols), [2 1 3]), [n n*nKers])')); 
C=C(1:n, 1:n); 

traceIndex = bsxfun(@plus, 1:(n+1):(n^2), (0:nKers-1)'*n^2); 
% compute 
tr_j = sum(REthetaSq(traceIndex), 2); % Tr[R_j EthetaSq]

val = alpha*tr_j - sum(log(abs(diag(C))))*2; % F(alpha) = Tr[R(alpha) EthetaSq - log det R(alpha)

if nargout>1
    L = inv(C); % triangular, this is kinda ok
    RinvR_j = mtimes3(L*L', multiKernels); % R(alpha)^-1 R_j
    
    tr_inv_j = sum(RinvR_j(traceIndex), 2); %  Tr(R(alpha)^-1 R_j)
    
    grad = tr_j - tr_inv_j; % dF/d alpha_j = Tr( R_j EthetaSq ) - Tr(R(alpha)^-1 R_j)
    
    
   
    if nargout>2
        hess = squeeze(sum(sum(bsxfun(@times, RinvR_j, permute(RinvR_j, [2 1 4 3])), 1), 2)); 
        % d^2 F/d alpha_j d alpha_i = Tr(R(alpha)^-1 R_j R(alpha)^-1 R_i )
    end
    
end

end