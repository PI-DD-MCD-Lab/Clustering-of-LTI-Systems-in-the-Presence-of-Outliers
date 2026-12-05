function A = T(u,N,n,u_0)
% Compute the toeplitz matrix of u, eventually using the
% initial conditions in u_0

    if nargin<4
        u_0 = zeros(n-1,1);
    end
    u_0 = flipud(u_0);
    m = N - length(u);
    A = toeplitz([u;zeros(m,1)],[u(1) u_0']);
end
