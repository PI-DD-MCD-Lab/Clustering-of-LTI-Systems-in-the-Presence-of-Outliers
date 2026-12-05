function hypers = Q_2_s(y,U,theta_hat,TC)
% Returns hypers = [lambda,gamma]

n = size(TC,1);

% optimize beta and gamma over a grid
grid = linspace(.4,.96,100);

tau_hat = theta_hat(3:end);

D_hat = diag(1./tau_hat);

K_hat = theta_hat(1)*theta_hat(2).^TC;

Delta = diag(ones(n,1))-diag(ones(n-1,1),1);

% build some convenient guys

P_hat = inv(K_hat*(U'*D_hat*U) + eye(n))*K_hat;

%P = (U'*D*U + inv(K));
C_hat  = P_hat*U'*D_hat;

m_g = C_hat*y;

H = Delta*(m_g*m_g'+P_hat)*Delta';
h = diag(H);

% Grid search for optimal beta
cost_beta = Inf;

for param = grid
    w_beta = (1/(param-param^2)./(param.^[0:n-1]))';
    w_beta(end) = w_beta(end)*(1-param);
    
   
    V_beta = n*log(sum(h.*w_beta)) + sum(log(1./w_beta));
    
    l = sum(h.*w_beta)/n;
    
    
%     [L,S,M] = svd(param.^TC);
%     SS = diag(1./diag(S));
%     l = trace(SS*L'*(P_hat+m_g*m_g')*M)/n;
%     % Optimize lambda
%      %l = trace(inv(param.^TC)*(P_hat+m_g*m_g'))/n;
%     % Optimize beta
%     
%     lg = sum(log(diag(S)));
%     %R = sum(svd(inv(l*param.^TC)*(P_hat+m_g*m_g')));
%     V_beta = lg+n*log(l);
%     
    %V_beta = log(det(l*param.^TC))+trace(inv(l*param.^TC)*(P_hat+m_g*m_g'));

    if V_beta < cost_beta
        cost_beta = V_beta;
        hypers(2) = param;
        hypers(1) = l;
    end
end
