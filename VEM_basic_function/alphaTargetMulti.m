
function [val, grad, hess] = alphaTargetMulti(multiKernels,multiKernelChols,EthetaSq, alpha,n)
nKers = size(multiKernels,3); 

L = triu(qr(reshape(permute(bsxfun(@times, reshape(sqrt(alpha),[1 1 nKers]), multiKernelChols), [2 1 3]), [n n*nKers])')); 
L=L(1:n, 1:n); 
C = inv(L); % triangular, this is kinda ok
Pinv = C*C'; 
PinvEthetaSq = Pinv*EthetaSq; % P_j^{-1} EthetaSq

val = trace(PinvEthetaSq) + sum(log(abs(diag(L))))*2; % F(alpha) = Tr[P(alpha)^-1 EthetaSq] + log det P(alpha)

if nargout>1
    traceIndex = bsxfun(@plus, 1:(n+1):(n^2), (0:nKers-1)'*n^2); 
    PinvP_j = mtimes3(Pinv, multiKernels); % P(alpha)^-1 P_j
    
    PinvP_jPinvEthetaSq = mtimes3(PinvP_j, PinvEthetaSq); 
    
    
    grad = -sum(PinvP_jPinvEthetaSq(traceIndex), 2) + sum(PinvP_j(traceIndex), 2); 
% = -tr(P^-1 P_j P^-1 EthetaSq) + tr(P^-1 P_j)
    
%     grad = tr_j - tr_inv_j; % dF/d alpha_j = Tr( R_j EthetaSq ) - Tr(R(alpha)^-1 R_j)
    
    
   
    if nargout>2
        hess = squeeze(sum(sum(bsxfun(@times, PinvP_j, ...
            permute(2*PinvP_jPinvEthetaSq - PinvP_j, [2 1 4 3])), 1), 2));
%         hess = squeeze(sum(sum(bsxfun(@times, PinvP_j, ...
%             permute(2*PinvP_jPinvEthetaSq, [2 1 4 3])), 1), 2));
%         traceIndex2 = bsxfun(@plus, 1:(n+1):(n^2), (0:nKers^2-1)'*n^2); 
%         PinvP_iPinvP_j = mtimes3(permute(PinvP_j, [1 2 4 3]), PinvP_j); 
%         traceThingy2 = mtimes3(PinvP_iPinvP_j,(2*PinvEthetaSq - eye(size(PinvEthetaSq)))); 
%         hess = sum(traceThingy2(traceIndex2), 2); 
%         hess = reshape(hess, nKers, nKers);
        hess = 0.5*(hess+hess'); 
        % d^2 F/d alpha_j d alpha_i = Tr(R(alpha)^-1 R_j R(alpha)^-1 R_i )
    end
    
end

end