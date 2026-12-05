%function [Phi_t,Y_t] = data_reshape(z,nb,nk,Sigma,Nsys)
function [Phi_t,Y_t] = data_reshape(z,nb,nk,Nsys)
[Nd, ~, Nu, Ne] = size(z);
Nd = Nd/Nsys;
ind = cumsum(nb+1-nk); ind = [0 ind]; % index of the estimated FIR parameters for each of Nu blocks
Nth = ind(end); 
Phi =[];
yt = [];

dom = pvget(z,'Domain');

if lower(dom(1)) == 't'
    

    for itp = 1:Nsys
        y = pvget(z((itp-1)*Nd+1:itp*Nd,:,:),'OutputData');
        u = pvget(z((itp-1)*Nd+1:itp*Nd,:,:),'InputData');        
        Ney = sum(Nd-max(nb));
        yt_temp = zeros(Ney,1);
        Phi_temp = zeros(Nth,Ney);
        nt = cumsum(Nd-max(nb)); nt = [0 nt];

        for ni = 1:Nu
            for ne = 1:Ne
                for nj = 1:Nd(ne)-max(nb)
                    Phi_temp(ind(ni)+1:ind(ni+1),nj+nt(ne)) = flipud(u{ne}(nj+max(nb)-nb(ni):(nj+max(nb)-nk(ni)),ni));
                end
            end
        end
        Phi = [Phi Phi_temp];

        for ne = 1:Ne
            yt_temp(nt(ne)+1:nt(ne+1)) = y{ne}(max(nb)+1:end);
        end
        
        yt = [yt;yt_temp];
    end
    
    % Calculate the QR factor of Phi and yt
    %X = qr(A) return a matrix X such that triu(X) is the upper triangular factor R.
    %Rt = triu(qr([Phi' yt]));
   % Sigmasqrt_inv = eye(size(Sigma_sigma_k,1))/(Sigma_sigma_k^0.5);
   % datak_new =  Sigmasqrt_inv * datak;
   % uk_new = Sigmasqrt_inv * phik;      
   
    %Sigmasqrt_inv = eye(size(Sigma,1))/(Sigma^0.5);
    %Y_tilde = Sigmasqrt_inv * yt;
    %Phi_tilde = Sigmasqrt_inv * Phi';    
    Y_t = yt;
    Phi_t = Phi';
    
end
