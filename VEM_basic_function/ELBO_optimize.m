
function [hyper, ELBOmax, lambda] = ELBO_optimize(param, hyper_k, y, Phi, overshootOptim, currentELBO)
hyper = hyper_k; 
persistent opt opt2; 

% compute some useful quantities. See ELBO()
[N, n] = size(Phi); 



if isempty(opt2)
    opt2 = optimoptions('fmincon',...
        'Algorithm','trust-region-reflective', ...
        ...'Algorithm','interior-point', ...
        'SpecifyObjectiveGradient', true, 'HessianFcn','objective', ...
        'OptimalityTolerance', 1e-2, 'FunctionTolerance', 1e-2, 'Display', 'off'...
        );
    
end

% update sigma^2
hyper.sigma2 = param.stats.EZ' * ( y.^2 - 2*y.*(Phi*param.theta.mu) + param.stats.EphithetaSq )/N;


% update eta_z
if hyper.type == 't'
    % update nu; explicit approximate expression (by inspection)
    % accurate within 0.01 of the correct optimum. 
    ebar = (param.stats.EsumZ-param.stats.EsumlogZ)/N;
    hyper.nu = 1/(ebar-1) + .44*(1-2*atan(ebar/2.3)/pi); 
elseif hyper.type == 'b'
    targetC = @(ab)confluentTargetHelper(ab,N,param.stats.EsumlogZ, param.stats.Esumlog1mZ);
    
%     a = fminbnd(@(a)targetC([a,hyper.b]), 0.51, 20); 
%     if isscalar(a)
%         hyper.a = a;
%     end
%     b = fminbnd(@(b)targetC([hyper.a,b]), 0, 1); 
%     if isscalar(b)
%         hyper.b = b;
%     end
    
    ab = fmincon(targetC, [hyper.a; hyper.b],...
        [],[],[],[],[0.01; 0], [20;1],[],opt2); 
    if numel(ab)==2
        hyper.a = ab(1);
        hyper.b = ab(2);
    end
        
elseif hyper.type == 'g'
    % eta_z is empty
else 
    error('unknown noise model!'); 
end

% optimize alpha. 

% if the target function is explicitly specified, pick it. Else use helper
target = @(alpha) alphaTargetHelper(hyper, param.stats.EthetaSq, alpha, n);


if isempty(opt)
    if isempty(hyper.kernel.alphaCon) 
    opt = optimoptions('fmincon',...
        'Algorithm','trust-region-reflective', ...
        ...'Algorithm','interior-point', ...
        'SpecifyObjectiveGradient', true, 'HessianFcn','objective', ...
        'OptimalityTolerance', 1e-8, 'FunctionTolerance', 1e-8, 'Display', 'off'...
        );
    else
    opt = optimoptions('fmincon',...
        ...'Algorithm','trust-region-reflective', ...
        'Algorithm','interior-point', ...
        ...'SpecifyObjectiveGradient', true, 'HessianFcn','objective', ...
        'OptimalityTolerance', 1e-5, 'FunctionTolerance', 1e-5, 'Display', 'off'...
        );
    end
end

try
    [newalpha, ~, ~, ~, lambda] = fmincon(target, hyper.alpha, [],[],[],[], ...
            hyper.kernel.alphaLB, hyper.kernel.alphaUB, hyper.kernel.alphaCon, ...
            opt);
catch err
    sin(1);
end


% possibly, do a larger jump in order to improve convergence speed. 
corralpha = newalpha + overshootOptim*(newalpha-hyper.alpha); 
hyper.alpha = corralpha; 
ELBOcorr = ELBO(param, hyper, y, Phi);
% do not do a larger jump if it decreases ELBO. 
% This ensures convergence to a local extremum
% even though we are not maximizing in a strict
% sense.  We are however, increasing the bound. 
if (ELBOcorr <= currentELBO) 
    hyper.alpha = newalpha; 
    ELBOmax = ELBO(param, hyper, y, Phi);
else
    ELBOmax = ELBOcorr; 
end

 

end