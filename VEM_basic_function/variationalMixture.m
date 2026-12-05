skewNormalData; 
N = 2000;
y = y(:, 1:N); 
yy = y; 
J = 30; 
y = permute(y, [1 3 2]); 
% ye = permute(y, [3 2 1]); 
% yet = permute(ye, [3 2 1]);
[~, centers] = kmeans(yy', J); centers = centers';  
rng(2)
% p(pi_{1:J}) = Dirichlet(alpha_0)
alpha_0 = 1*ones(1,J); 
alpha = alpha_0;
Elogpi = psi(alpha) - psi(sum(alpha)); 
Epi = alpha /sum(alpha);
% p(w_jk) = Categorical(w_jk|pi_j), j = 1, ..., J, k = 1, ..., N
Pw = repmat(exp(Elogpi)/sum(exp(Elogpi)), 1,1, N); 
% p(z_k) = ExpSkewBeta(a,b,0), k = 1, ..., N
a = 1;
b = 0.005; 
c = zeros(1,1,N); 
Ez = Eskewbeta(a,b,c(:)); Ez = permute(Ez, [3 2 1]); 
% p(mu_j, Lambda_j) = NormWish(0, beta_0, W_0, nu_0)
nu_0 = 2.025; 
W_0 = 1*[0.001, 0; 0, 0.001]; 
beta_0 = 10; 
beta = beta_0 + sum(Pw.*Ez, 3); 
nu = nu_0 + beta; 
m = randn(size(y,1), J)*10; 
% m = centers + 1*randn(size(y,1), J); 
W = repmat(W_0, [1 1 J]); 

Edelta2 = zeros(1,J,N);
ElogLambda = zeros(1,J,N); 

% compute E[(y_k - mu_j)^T Lambda_j (y_k - mu_j) ]
for jj = 1:J
    Edelta2(1,jj,:) = beta(jj)^-size(y,1) + mtimes3(permute(y-m(:,jj,:),[2 1 3]), mtimes3(nu(jj)*W(:,:,jj), y-m(:,jj,:))); 
    ElogLambda(1,jj,:) = log(det(W(:,:,jj))) + size(y,1)*log(2) + mvpsi(size(y,1), nu(jj)/2); 
end


%%
for ii = 1:100
    
    % variational iteration w
    logPw = Elogpi + Ez.*(-0.5*Edelta2 + 0.5*ElogLambda);
%     logPw = logPw - logsumexp(logPw, 2); 
    Pw = exp(logPw);
    Pw = Pw./sum(Pw, 2); 
    
    
    % variational iteration pi
    alpha = alpha_0 + sum(Pw, 3); 
    Elogpi = psi(alpha) - psi(sum(alpha)); 
    Epi = alpha /sum(alpha);
    
    % variational iteration z
    c = sum(Pw.*(Edelta2 + ElogLambda), 2); 
    Ez = Eskewbeta(a,b,c(:)); Ez = permute(Ez, [3 2 1]); 
%     Ez = ones(1,1,N);
    

    
    % variational iteration (mu, Lambda)
    Nbar = sum(Pw.*Ez, 3);
    ybar = Nbar.\sum(Pw.*Ez.*y, 3);
    S = []; 
    for jj = 1:J
        S(:,:,jj) = Nbar(jj)\sum(Pw(:,jj,:).*Ez.*(y-ybar(:,jj)).*permute(y-ybar(:,jj), [2 1 3]), 3); 
    end
    beta = beta_0 + Nbar; 
    m = beta.\Nbar.*ybar; 
    nu = nu_0 + 1 + Nbar;
%     beta = beta_0 + sum(Pw.*Ez, 3); 
%     m = beta.\sum(Pw.*Ez.*y, 3); 
%     nu = nu_0 + 1 + sum(Pw.*Ez, 3); 
    for jj = 1:J
%         W(:,:,jj) = inv(inv(W_0) + sum(Pw(:,jj,:).*Ez.*y.*permute(y, [2 1 3]), 3)...
%                 - beta(jj)*m(:,jj)*m(:,jj)');
        W(:,:,jj) = inv(inv(W_0) + Nbar(jj).*S(:,:,jj) + beta_0*Nbar(jj)/beta(jj)*(ybar(:,jj) * ybar(:,jj)')); 
    end
    % compute E[(y_k - mu_j)^T Lambda_j (y_k - mu_j) ]
    for jj = 1:J
        Edelta2(1,jj,:) = size(y,1)./beta(jj) + mtimes3(permute(y-m(:,jj,:),[2 1 3]), mtimes3(nu(jj)*W(:,:,jj), y-m(:,jj,:))); 
        ElogLambda(1,jj,:) = log(det(W(:,:,jj))) + size(y,1)*log(2) + mvpsi(size(y,1), nu(jj)/2); 
    end
    

end

for jj = 1:J
    cov(:,:,jj) = inv(W(:,:,jj)*(nu(jj)-size(y,1)-1)); 
    cholcov(:,:,jj) = chol(cov(:,:,jj)); 
end

%%
weights=mean(Pw,3); 
sig = (weights>.001);
weights(sig)


clf(figure())
plot(yy(1,:), yy(2,:), '.', 'MarkerSize', 7)
hold on
th = 0:.001:2*pi;

for jj = find(sig)
    covcirc  = m(:,jj)+cholcov(:,:, jj)*[cos(th); sin(th)]; 
    plot(covcirc(1,:), covcirc(2,:), 'linewidth', 5*weights(jj)); 
end

plot(centers(1,:), centers(2,:), 'x', 'linewidth', 2)