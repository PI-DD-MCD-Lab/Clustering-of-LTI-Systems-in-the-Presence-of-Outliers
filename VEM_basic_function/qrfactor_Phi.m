function [Rt, Ney, sigma, yt, Phi] = qrfactor_Phi(z,nb,nk)

[Nd, ~, Nu, Ne] = size(z);
ind = cumsum(nb+1-nk); ind = [0 ind]; % index of the estimated FIR parameters for each of Nu blocks
Nth = ind(end);
Rt = zeros(0,Nth+1);


dom = pvget(z,'Domain');

if lower(dom(1)) == 't'
    
    y = pvget(z,'OutputData');
    u = pvget(z,'InputData');
    
    Ney = sum(Nd-max(nb));
    yt = zeros(Ney,1);
    Phi = zeros(Nth,Ney);
    nt = cumsum(Nd-max(nb)); nt = [0 nt];
    
    for ni = 1:Nu
        for ne = 1:Ne
            for nj = 1:Nd(ne)-max(nb)
                Phi(ind(ni)+1:ind(ni+1),nj+nt(ne)) = flipud(u{ne}(nj+max(nb)-nb(ni):(nj+max(nb)-nk(ni)),ni));
            end
        end
    end
    
    
    for ne = 1:Ne
        yt(nt(ne)+1:nt(ne+1)) = y{ne}(max(nb)+1:end);
    end
    
    % Calculate the QR factor of Phi and yt
    Rt = triu(qr([Phi' yt]));
    try
        Rt = Rt(1:Nth+1,:);
    catch
        Rt = [Phi' yt];
    end
    
end

if lower(dom(1)) == 'f'
    
    if min(z.Frequency) == 0
        zt = ifft(z);
        z = fft(zt,size(zt,1),'compl');
    end
    
    nz = nyqcut(complex(z));
    y = pvget(nz,'OutputData');
    u = pvget(nz,'InputData');
    w = pvget(nz,'Radfreqs');
    Ts = pvget(nz,'Ts');
    
    Nd = size(nz,1);
    Ney = sum(Nd);
    
    nt = cumsum(Nd); nt = [0 nt];
    yt = zeros(Ney,1);
    Phi = zeros(Nth,Ney);
    
    for ne = 1:Ne
        for ni = 1:Nu
            OM = exp(-1i*(nk(ni):nb(ni))'*w{ne}'*Ts{ne});
            tempM = (OM.').*(u{ne}(:,ni)*ones(1,nb(ni)-nk(ni)+1));
            Phi(ind(ni)+1:ind(ni+1),nt(ne)+1:nt(ne+1)) = tempM.';
        end
        yt(nt(ne)+1:nt(ne+1)) = y{ne};
    end
    
    % Calculate the QR factor of Phi and yt
    if norm(imag(triu(qr([Phi.' yt])))) > 1e-4
        warning('The frequency domain data processing is not handled appropriately!')
    end
    Rt = real(triu(qr([Phi.' yt])));
    try
        Rt = Rt(1:Nth+1,:);
    catch
        Rt = [Phi.' yt];
    end
    
end

% Calculate the variance of the measurement noise

if Ney > Nth && cond((Rt(:,1:Nth)'*Rt(:,1:Nth)))<1e+12
    X = (Rt(:,1:Nth)'*Rt(:,1:Nth))\Rt(:,1:Nth)'*Rt(:,end);
    sigma = sum((Rt(:,end)-Rt(:,1:Nth)*X).^2)/(Ney-Nth);
else
    Nrdth = floor(min(0.8*Ney,Nth)/Nu);
    rdthind = [];
    for ni = 1:Nu
        rdthind = [rdthind ind(ni)+1:ind(ni)+min(nb(ni),Nrdth)];
    end
    Nrdy = 0;
    X = (Rt(Nrdy+1:end,rdthind)'*Rt(Nrdy+1:end,rdthind))\Rt(Nrdy+1:end,rdthind)'*Rt(Nrdy+1:end,end);
    sigma = sum((Rt(Nrdy+1:end,end)-Rt(Nrdy+1:end,rdthind)*X).^2)/(Ney-Nrdy-length(rdthind));
end