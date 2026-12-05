
function [val, grad, hess] = alphaTargetHelper(hyper, EthetaSq, alpha, n)

if isempty(hyper.kernel.alphaTarget)
    if nargout==1
        valTr = hyper.kernel.traceProdR(EthetaSq, alpha, n);
        valDet = hyper.kernel.logdetC(alpha, n); 

        val  = valTr  - 2*valDet; 
    else
        [valTr, gradTr, hessTr] = hyper.kernel.traceProdR(EthetaSq, alpha, n);
        [valDet, gradDet, hessDet] = hyper.kernel.logdetC(alpha, n); 

        val  = valTr  - 2*valDet; 
        grad = gradTr - 2*gradDet; 
        hess = hessTr - 2*hessDet; 
    end
else
    if nargout==1
        val = hyper.kernel.alphaTarget(EthetaSq, alpha, n);
    else
        [val, grad, hess] = hyper.kernel.alphaTarget(EthetaSq, alpha, n);
    end
end


end