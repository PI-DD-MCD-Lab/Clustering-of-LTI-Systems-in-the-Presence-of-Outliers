%function  [thtmp, M, estinfo, Phi,y,ker_Mat] = rfir_modified(varargin)
function  [theta,estinfo, Phi,y,ker_Mat,cov_Mat,P_chol, LR1inv] = rfir_modified(varargin)
%new_rfir	Construct an FIR model using regularization method.
%
%   M = new_rfir(z,nb,kernel) or
%   M = new_rfir(z,[nb,nk],kernel) or
%   M = new_rfir(z,{nb,nk},kernel)
%
%   estimate an FIR model represented by:
%   y(t) = B(q) u(t-nk) +  e(t)
%   where:
%       nb = order of B polynomial + 1
%       nk = input delay (in number of samples)
%       Ny = number of output
%       Nu = number of inputs
%
%   The estimated model is delivered as an IDPOLY object. Type "help
%   idpoly" for more information on IDPOLY objects.
%
%   Output:
%       M : IDPOLY model containing estimated values for B
%       polynomials along with their structure information. When Ny = 1,
%       M is a multi-input idpoly model. When Ny > 1, Jl is temporarily
%       a Ny by 1 cell array with each element as a multi-input idpoly model.
%       In the future version, Jl will be a multi-input-multi-ouput idpoly model.
%
%   Inputs:
%       z : The estimation data as an IDDATA. Use IDDATA object for input-output
%       time domain signals. Type "help iddata" for more information.
%
%       nb and nk: Orders and delays of the FIR model. nb must be specified
%       but nk can be omitted and the default value of nk is 1. Both nb and
%       nk can be scalar, which assumes all FIR models will have the same
%       order and input delay. nb can also be a Ny by 1 column vector, each
%       element of which indicates the order of all FIR models associated
%       with that ouput. nk can also be a Ny by Nu matrix, through which the
%       delays of each FIR model can be set individually.
%
%       kernel: the structure of the regularization matrix. The following
%       kernels are supported:
%            CS: qubic spline kernel
%            SE: squared exponential kernel
%            SS: stable spline kernel
%            HF: high frequency stable spline kernel
%            DI: diagonal kernel
%            TC: tuned and correlated kernel
%            DC: diagonal and correlated kernel
%       kernel can be a char (e.g., kernel = 'DC'), which assumes all FIR models
%       use the same kernel. kernel can also be a Ny by Nu cell array,
%       through which the kernels of each FIR model can be set individually.
%       More information about the structure of the regularization matrix and
%       the regulariation method can be found in literature.
%
%
%  Author: Tianshi Chen

%% check No. of inputs
%narginchk(3,3); % data, [nb nk], kernel
narginchk(3,5); % data, [nb nk], kernel, sigma
%% front matter
% decomopse the inputs and check applicability
%for j = 1:length(varargin)
for j = 1:3 %length(varargin)-2
    if isa(varargin{j},'iddata')
        data = varargin{j};
    else if isscalar(varargin{j}) || isnumeric(varargin{j})
            nbnk = varargin{j};
        else if ischar(varargin{j})
                kernel = upper(varargin{j});
            else if iscell(varargin{j})
                    tmp = varargin{j};
                    if isnumeric(tmp{1})
                        nbnk = tmp;
                    else
                        kernel = upper(tmp);
                    end
                end
            end
        end
    end
end

if iscell(varargin{4})
    Sigma_t = varargin{4}; 
    Sigma = Sigma_t{1};
end

if isscalar(varargin{5})
    Nsys = varargin{5};  
end



if realdata(data)
    [Nd, Ny, Nu, Ne] = size(data);
    Nd = Nd/Nsys;
    dom = pvget(data,'Domain');
else
    error('Error in the data: only real-valued signals supported.');
end



if isscalar(nbnk)
    nb = nbnk*ones(Ny,Nu); nk = ones(Ny,Nu);
end

if isnumeric(nbnk) && ~isscalar(nbnk)
    if isequal(size(nbnk),[1 2])
        nb = nbnk(1)*ones(Ny,Nu); nk = nbnk(2)*ones(Ny,Nu);
    else if isequal(size(nbnk),[Ny Nu])
            nb = nbnk; nk = ones(Ny,Nu);
        else
            error('Error in the order (nb) and delay (nk) parameter matrix: Dimension mismatch with that of the MIMO system.')
        end
    end
end

if iscell(nbnk)
    if isequal(size(nbnk{1}),[Ny Nu]) && isequal(size(nbnk{2}),[Ny Nu])
        nb = nbnk{1}; nk = nbnk{2};
    else
        error('Error in the order (nb) and delay (nk) parameter matrix: Dimension mismatch with that of the MIMO system.')
    end
end


if ischar(kernel)
    tmp = kernel;
    kernel = cell(Ny,Nu);
    for i = 1:Nu
        for j = 1:Ny
            kernel{j,i} = tmp;
        end
    end
else if iscell(kernel)
        if ~isequal(size(kernel),[Ny Nu])
            error('Error in the kernel allocation matrix: Dimension mismatch with that of the MIMO system.')
        end
    end
end

indth = zeros(Ny,Nu+1);
for j = 1:Ny
    ind = cumsum(nb(j,:)+1-nk(j,:));  % ind: index of the estimated FIR parameters for each of Nu blocks
    indth(j,:) = [0 ind];
    
    for i = 1:Nu
        if ~strcmp(kernel{j,i},{'CS' 'SE' 'DI' 'SS' 'HF' 'TC' 'DC' 'NEW1' 'NEW11' 'NEW2' 'NEW3','OB','OB2'})
            error(['Error in output channel No.' num2str(j) ': No such kernel ' kernel{j,i} ' supported.']);
        end
    end
end


 

 
%% main body

th = cell(Ny,1);
hp = cell(Ny,1);
hpini = cell(Ny,1);
obj = zeros(Ny,1);
exflg = zeros(Ny,1);
%sigma = zeros(Ny,1);
indhp = zeros(Ny,Nu+1);
% gradient = cell(Ny,1);
% hessian = cell(Ny,1);
% otpt = cell(Ny,1);
condNb = zeros(Ny,1);
ker_cell = cell(Ny,1);
cov_cell = cell(Ny,1);
LR1inv_cell = cell(Ny,1);
P_chol_cell = cell(Ny,1);
% alg = {'trust-region-reflective','active-set', 'interior-point','sqp'};
% options = optimset('GradObj','on','Hessian','on','Hessian','user-supplied','Algorithm',alg{1},'Display','off');
%Sigma = Sigma_t{1};
for j = 1:Ny
    z = data(:,j,:);
    %Sigma = Sigma_t{1};
    [hpini{j}, Rt, Ney, indhp(j,:),lb,ub, Phi,y] = ini_rfir_miso(z,nb(j,:),nk(j,:),kernel(j,:),Sigma,Nsys );
    ff = @(x)nglglklhd_simp(x,Rt, Ney, kernel(j,:),Sigma,indth(j,:), indhp(j,:),lb,ub   , Phi,y);
    %[hp{j}, obj(j), exflg(j)] = fminsearch(ff,hpini{j}); 
    opt = optimset('MaxFunEvals',200000,'Display','off');
    [hp{j}, obj(j), exflg(j)] = fmincon(ff,hpini{j},[],[],[],[],lb,ub,[],opt);
    %      ff = @(x)nglglklhd_simp(x,Rt, Ney, kernel(j,:),sigma(j),indth(j,:), indhp(j,:));
    %      [hp{j} obj(j) exflg(j) otpt{j}] = fminsearch(ff,hpini{j});
    [~, condNb(j), th{j}, ker_cell{j}, cov_cell{j},P_chol_cell{j}, LR1inv_cell{j} ] = nglglklhd_simp(hp{j},Rt, Ney, kernel(j,:),Sigma,indth(j,:), indhp(j,:),lb,ub    , Phi,y);
    ker_Mat = ker_cell{j};
    cov_Mat = cov_cell{j};
    theta = th{j};
    LR1inv = LR1inv_cell{j};
    P_chol = P_chol_cell{j};
end


% output the estimated model and associated structure information
% {
if Ny == 1
    M =  idpoly();
else
    M = idarx();
end

for j = 1:Ny
    
    thtmp = th{j};
    mtmp = idpoly();
    
    for i = 1:Nu
        md = idpoly(1,[zeros(1,nk(j,i)) thtmp(indth(j,i)+1:indth(j,i+1))']);
        mtmp = [mtmp md];
    end
    
    %mtmp.NoiseVariance =  Sigma;%sigma(j);
    estinfo = mtmp.estimationinfo;
    estinfo.Status =  ['estimated ' 'model'];
    estinfo.Method =  'new_rfir';
    estinfo.DataLength =  Nd;
    estinfo.DataDomain =  'Time';
    estinfo.InitialState ='Zero';
    estinfo.IniHyperparameter = hpini{j}';
    estinfo.Hyperparameter = hp{j}';
    estinfo.Hyperpartition = indhp(j,:)';
    estinfo.Kernel = [kernel{j,:}];
    %     estinfo.Optimizationinfo = struct('Minimizer','fmincon', 'options', options, 'Gradient',gradient{j},'Hessian', hessian{j},'Exitflag', exflg(j),'Optinfo', otpt{j});
    estinfo.obj = obj(j);
    estinfo.cond =  condNb;
    try
        mtmp.est = estinfo;
    catch
    end
    if Ny == 1
        M = mtmp;
    else
        if j == 1
            M = idarx(mtmp);
        else
            M = [M;idarx(mtmp)];
        end
    end
end
%}



%%

function [hpini, Rt, Ney, ind2, lb, ub, Phi,y] = ini_rfir_miso(z,nb,nk,kernel,Sigma,Nsys)

Nu = size(z,3);

% construct the regression matrix Phi for sys-id
[Rt, Ney, Phi,y] = qrfactor_Phi(z,nb,nk,Sigma,Nsys);
% use Rt for calculating theta and Phi, y for calculating MSE

% Initialize the prior hyperparameter
ind2 = zeros(1,Nu);
hpini = [];
lb = [];
ub = [];
% % 
tol = sqrt(eps);
%tol = 0.01;
% %
for ni = 1:Nu
    
    if strcmp(kernel{ni}, 'DC')
        lbi = [tol -1+tol -inf]';
        ubi = [1-tol 1-tol +inf]';
        %lbi = [tol -1+tol -inf]';
        %ubi = [1-tol 1-tol +2]';       
    end
    
    if sum(strcmp(kernel{ni}, {'SS' 'HF' 'DI' 'TC' 'NEW1' 'NEW11'}))
        lbi = [tol -inf]';
        ubi = [1-tol +inf]';
        %lbi = [tol -inf]';
        %ubi = [1-tol +2]';       
    end
    %{
    if strcmp(kernel{ni}, 'CS')
        beta = 1;
        lbi = -inf;
        ubi = +inf;
    end
    if strcmp(kernel{ni}, 'SE')
        lbi = [tol  -inf]';
        ubi = [+inf +inf]';
    end
    
    if sum(strcmp(kernel{ni}, {'OB'}))
        lbi = [-1+tol -inf]';
        ubi = [ 1-tol +inf]';
    end
    
    if sum(strcmp(kernel{ni}, {'OB2'}))
        lbi = [-1+tol tol -inf]';
        ubi = [ 1-tol 1 +inf]';
    end
    
    
    if strcmp(kernel{ni}, 'NEW2')
        lbi = [tol tol -inf]';
        ubi = [1-tol 1-tol +inf]';
    end
    if strcmp(kernel{ni}, 'NEW3')
        lbi = [tol -3 -inf]';
        ubi = [1-tol +inf +inf]';
    end
    %}
    
    if Nu == 1
        Rti = Rt;
    else
        %Rti = qrfactor_Phi(z(:,:,ni),nb(ni),nk(ni));
        Rti = qrfactor_Phi(z(:,:,ni),nb(ni),nk(ni),Sigma,Nsys);
    end
    
    if ~sum(strcmp(kernel{ni},{'NEW2' 'NEW3'}))
        %     beta =[0.5:0.1:0.9 0.99]';
        %     hpr = [-6 -4 -2 0:1:5];
        beta =[0.5:0.01:0.9 0.95]';
        hpr = [-6:0.5:10];
        %hpr = [-6:0.5:15];
        %hpr = [-6:5:50];
        obj = zeros(size(beta,1),size(hpr,2));
        for nj = 1:size(beta,1)
            for nm = 1:size(hpr,2)
                hpstart = [beta(nj)*ones(1,~strcmp(kernel{ni}, 'CS')) 0.99*ones(1,sum(strcmp(kernel{ni}, {'DC','OB2'}))) hpr(nm)]';
                %obj(nj,nm) = nglglklhd_simp(hpstart,Rti,Ney,kernel(ni),sigma,[0 nb(ni)+1-nk(ni)], [0 length(hpstart)],lbi,ubi);
                obj(nj,nm) = nglglklhd_simp(hpstart,Rti,Ney,kernel(ni),Sigma,[0 nb(ni)+1-nk(ni)], [0 length(hpstart)],lbi,ubi   ,Phi,y);
            end
        end
        
        [~, ind_bbeta] = min(obj(:));
        [indr, indc] = ind2sub([nj nm],ind_bbeta);
        hptmp = [beta(indr)*ones(1,~strcmp(kernel{ni}, 'CS')) 0.99*ones(1,sum(strcmp(kernel{ni}, {'DC','OB2'}))) hpr(indc)]';
    end
    
    %{
    if strcmp(kernel{ni},'NEW2')
        
        %     beta =[0.5:0.1:0.9 0.99]';
        %     hpr = [-6 -4 -2 0:1:5];
        beta =[0.5:0.01:0.9 0.95]';
        hpr = [-6:0.5:15];
        betahpr = beta;
        obj = zeros(size(beta,1),size(betahpr,1),size(hpr,2));
        for nj = 1:size(beta,1)
            for nr = 1:size(betahpr,1)
                for nm = 1:size(hpr,2)
                    hpstart = [beta(nj) betahpr(nr) hpr(nm)]';
                    obj(nj,nr,nm) = nglglklhd_simp(hpstart,Rti,Ney,kernel(ni),sigma,[0 nb(ni)+1-nk(ni)], [0 length(hpstart)],lbi,ubi);
                end
            end
        end
        [~, ind_bbeta] = min(obj(:));
        [indj, indr, indc] = ind2sub([nj nr nm],ind_bbeta);
        hptmp = [beta(indj) betahpr(indr) hpr(indc)]';
    end
    
    if strcmp(kernel{ni},'NEW3')
        beta =[0.1:0.1:0.9 0.95]';
        betahpr = [-3:0.1:1.5];
        hpr = [-6:0.5:15];
        
        obj = zeros(size(beta,1),size(betahpr,1),size(hpr,2));
        for nj = 1:size(beta,1)
            for nr = 1:size(betahpr,1)
                for nm = 1:size(hpr,2)
                    hpstart = [beta(nj) betahpr(nr) hpr(nm)]';
                    obj(nj,nr,nm) = nglglklhd_simp(hpstart,Rti,Ney,kernel(ni),sigma,[0 nb(ni)+1-nk(ni)], [0 length(hpstart)],lbi,ubi);
                end
            end
        end
        [~, ind_bbeta] = min(obj(:));
        [indj, indr, indc] = ind2sub([nj nr nm],ind_bbeta);
        hptmp = [beta(indj) betahpr(indr) hpr(indc)]';
        
    end
    %}
    
    %if Nu > 1
    %    hpstart = hptmp;
    %    ff = @(x)nglglklhd(x,Rti,Ney,kernel(ni),sigma,[0 nb(ni)+1-nk(ni)], [0 length(hpstart)]);
    %    hptmp = fmincon(ff,hpstart,[],[],[],[],lbi,ubi,[],options);
    %end
    
    hpini = [hpini; hptmp];
    lb = [lb; lbi];
    ub = [ub; ubi];
    ind2(ni) = length(hpstart);
    
end
ind2 = cumsum(ind2); ind2=[0 ind2];

%% qr factorization
function [Rt, Ney, Phi,yt] = qrfactor_Phi(z,nb,nk,Sigma,Nsys)

[Nd, ~, Nu, Ne] = size(z);
Nd = Nd/Nsys;
ind = cumsum(nb+1-nk); ind = [0 ind]; % index of the estimated FIR parameters for each of Nu blocks
Nth = ind(end);
Rt = zeros(0,Nth+1);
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
    
    Sigmasqrt_inv = eye(size(Sigma,1))/(Sigma^0.5);
    Y_tilde = Sigmasqrt_inv * yt;
    Phi_tilde= Sigmasqrt_inv * Phi';    
    Rt = triu(qr([Phi_tilde   Y_tilde]));
    
    try
        Rt = Rt(1:Nth+1,:);
    catch
        Rt = [Phi' yt];
    end
    
end

%{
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
%}

% Calculate the variance of the measurement noise
%{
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
%}

%%
%{
function Pt  = kernel_f2d(pole,decay,nPi)

break_ = false;
if isempty(decay)
    decay = 1;
    break_ = true;
end

% number of basis functions used
nb = 2;

% FIR model order 0,1,...,n, n=126
c = 2*pi/(nPi+1);
Pf = zeros(nPi+1,nPi+1);Pf_temp=Pf;
Gb = zeros(nPi+1,1);

for kk=nb:-1:1
    
    for i=1:nPi+1
        if pole >0
            Gb(i) = ((pole-exp(1i*c*(i-1)))/(1-exp(1i*c*(i-1))*pole))^kk;
        else
            Gb(i) = ((pole-exp(1i*c*(i-1)))/(1-exp(1i*c*(i-1))*pole))^kk*(-1)^(kk+1);
        end
    end
    for ii=1:nPi+1
        for jj=1:nPi+1
            if ii~=jj
                Pf_temp(ii,jj) = (1-Gb(ii)*(Gb(jj))')/(1-exp(1i*c*(ii-jj)));
            else
                Pf_temp(ii,jj) = kk*((1-abs(pole)^2)/abs(1-exp(1i*c*(ii-1))*pole)^2);
            end
        end
    end
    
    Pf = Pf + decay^(kk-1)*Pf_temp;
    if break_ == true
        break;
    end
    
end
Pt = real(ifft(ifft(Pf)')*(nPi+1));
% Equivalent way:
% F = zeros(nPi+1,nPi+1);
% for ii=1:nPi+1
%     for jj=1:nPi+1
%         F(ii,jj) = exp(-1i*2*pi*(ii-1)*(jj-1)/(nPi+1))/sqrt(nPi+1);
%     end
% end
%Pt = real(F'*Pf*F);

Pt = Pt(2:end,2:end);

fl=0;
kk=4;
while fl==0
    try
        chol(Pt);
        fl = 1;
    catch
        Pt = Pt + 10^(kk)*eps*eye(size(Pt));
        kk = kk + 1;
    end
end

%%
function Pt  = kernel_f2d_ext(pole,decay,nPi)

% number of basis functions used
nb = 5;

% FIR model order 0,1,...,n, n=126
c = 2*pi/(nPi+1);
Pf = zeros(nPi+1,nPi+1);

for i=1:nPi+1
    for j=1:nPi+1
        for k=1:nb
            Pf(i,j) = Pf(i,j) + decay^(k-1)*(1-pole^2)/(1-pole*exp(1i*c*(i-1)))/(1-pole*exp(-1i*c*(j-1)))*...
                ((pole-exp(1i*c*(i-1)))/(1-pole*exp(1i*c*(i-1)))*(pole-exp(-1i*c*(j-1)))/(1-pole*exp(-1i*c*(j-1))))^(k-1);
            if i==j
                Pf(i,j)=real(Pf(i,j));
            end
        end
    end
end


Pt = real(ifft(ifft(Pf)')*(nPi+1));
% Equivalent way:
% F = zeros(nPi+1,nPi+1);
% for ii=1:nPi+1
%     for jj=1:nPi+1
%         F(ii,jj) = exp(-1i*2*pi*(ii-1)*(jj-1)/(nPi+1))/sqrt(nPi+1);
%     end
% end
%Pt = real(F'*Pf*F);

Pt = Pt(2:end,2:end);

fl=0;
kk=4;
while fl==0
    try
        chol(Pt);
        fl = 1;
    catch
        Pt = Pt + 10^(kk)*eps*eye(size(Pt));
        kk = kk + 1;
    end
end
%}
%%
function [obj, condNb, xest, Ker_matrix, cov_matrix, P_chol, LR1inv] = nglglklhd_simp(hp,Rt,Ney, kernel,Sigma,ind,ind2,lb,ub     , Phi,y)

warning('off', 'MATLAB:nearlySingularMatrix');

Nth = size(Rt,2) -1;
Nu = size(kernel,2);
P_chol = zeros(Nth,Nth);


chol_flag = 1;
cond_flag = 1;
ini_flag = 1;


for di = 1:Nu
    
    hyper = hp(ind2(di)+1:ind2(di+1));
    nPi = ind(di+1)-ind(di);
    Pi = zeros(nPi,nPi);
    
    lbi = lb(ind2(di)+1:ind2(di+1));
    ubi = ub(ind2(di)+1:ind2(di+1));
    
    ini_flag_di = sum(hyper<=ubi) + sum(hyper>=lbi);
    if ini_flag_di ~= 2*length(hyper)
        ini_flag = 0;
        break;
    end
    
    switch kernel{di}
        case 'TC'
            t=abs(hyper(1)).^(1:nPi); %exp(-beta*[1:nb])
            for dk=1:nPi
                for dj=1:nPi
                    Pi(dk,dj) =min(t(dk),t(dj));
                end
            end
            
        case 'DC'
            for dk = 1:nPi
                for dj = 1:nPi
                    Pi(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj));
                end
            end
            
        case 'SS'
            t=abs(hyper(1)).^(1:nPi);%exp(-beta*[1:nb])
            for dk=1:nPi
                for dj=1:nPi
                    Pi(dk,dj) = t(dk)*t(dj)*min(t(dk),t(dj))/2-min(t(dk),t(dj))^3/6;
                end
            end
        %{   
        case 'CS'
            for dk=1:nPi
                for dj=1:nPi
                    Pi(dk,dj) = dk*dj*min(dk,dj)/2-min(dk,dj)^3/6;
                end
            end
            
        case 'SE'
            for dk=1:nPi
                for dj=1:nPi
                    Pi(dk,dj) = exp(-(dk-dj)^2/(2*hyper(1)^2));
                end
            end
            
            
        case 'DI'
            t=abs(hyper(1)).^(1:nPi);%exp(-beta*[1:nb])
            Pi=diag(t);
            
        case 'SS'
            t=abs(hyper(1)).^(1:nPi);%exp(-beta*[1:nb])
            for dk=1:nPi
                for dj=1:nPi
                    Pi(dk,dj) = t(dk)*t(dj)*min(t(dk),t(dj))/2-min(t(dk),t(dj))^3/6;
                end
            end
            
        case 'HF'
            t=abs(hyper(1)).^(1:nPi);%exp(-beta*[1:nb])
            for dk=1:nPi
                for dj=1:nPi
                    if mod(dk+dj,2) == 0
                        Pi(dk,dj) = min(t(dk),t(dj));
                    else
                        Pi(dk,dj) = -min(t(dk),t(dj));
                    end
                end
            end
            
        case 'NEW1'
            %             for dk = 1:nPi
            %                 for dj = 1:nPi
            %                     %                 Pi(dk,dj) = min(abs(hyper(1))^dk,abs(hyper(1))^dj)-abs(hyper(1))^(dk+dj);
            %                     Pi(dk,dj) = min(dk,dj)*abs(hyper(1))^(dk+dj);
            %                 end
            %             end
            for dk = 1:nPi
                for dj = 1:nPi
                    Pi(dk,dj) = (hyper(1))^max(dk,dj)+(hyper(1))^(dk+dj);
                end
            end
            %             for dk = 1:nPi
            %                 for dj = 1:nPi
            %                     Pi(dk,dj) = (1-(min(dk,dj)+1)^(-1))*(hyper(1))^(dk+dj);
            %                 end
            %             end
            
        case 'NEW11'
            %             for dk = 1:nPi
            %                 for dj = 1:nPi
            %                     %                 Pi(dk,dj) = min(abs(hyper(1))^dk,abs(hyper(1))^dj)-abs(hyper(1))^(dk+dj);
            %                     Pi(dk,dj) = min(dk,dj)*abs(hyper(1))^(dk+dj);
            %                 end
            %             end
            %             for dk = 1:nPi
            %                 for dj = 1:nPi
            %                     Pi(dk,dj) = (hyper(1))^max(dk,dj)+(hyper(1))^(dk+dj);
            %                 end
            %             end
            for dk = 1:nPi
                for dj = 1:nPi
                    Pi(dk,dj) = (1-(min(dk,dj)+1)^(-1))*(hyper(1))^(dk+dj);
                end
            end
            
        case 'NEW2'
            for dk = 1:nPi
                for dj = 1:nPi
                    if hyper(1) == hyper(2)
                        %                 Pi(dk,dj) = min(abs(hyper(1))^dk,abs(hyper(1))^dj)-abs(hyper(1))^(dk+dj);
                        Pi(dk,dj) = min(dk,dj)*(hyper(1))^(dk+dj);
                    else
                        Pi(dk,dj) = sign(hyper(2)-hyper(1))*((hyper(1))^(max(dk,dj)-min(dk,dj))*(hyper(2))^(2*min(dk,dj)) - (hyper(1))^(dk+dj));
                    end
                end
            end
        case 'NEW3'
            %             for dk = 1:nPi
            %                 for dj = 1:nPi
            %                     %                     Pi(dk,dj) = (hyper(1))^(max(dk,dj)) + (exp(hyper(2))-1)*(hyper(1))^(dk+dj);
            %                     Pi(dk,dj) = (1+exp(hyper(2))-(min(dk,dj)+1)^(-1))*(hyper(1))^(dk+dj);
            %                 end
            %             end
            
            al = exp(hyper(2))*hyper(1);
            be = exp(hyper(2))*sqrt(1-hyper(1)^2);
            ga = 0.5*al;
            theta = acos(2*be/sqrt(4*be^2+4*(al-ga)^2));
            
            for dk = 1:nPi
                for dj = 1:nPi
                    Pi(dk,dj) = exp(-al*(dk+dj))*cos(be*(dk-dj))*(exp(2*(al-ga)*min(dk,dj))-1)/(4*be^2*(al-ga))...
                        - exp(-al*(dk+dj))*(exp(2*(al-ga)*min(dk,dj))*sin(2*be*min(dk,dj)+theta-be*(dk+dj)) - sin(theta-be*(dk+dj)) )...
                        /(2*be^2*sqrt(4*be^2+4*(al-ga)^2));
                end
            end
        case 'OB'
            Pi  = kernel_f2d(hyper(1),'',nPi);
        case 'OB2'
            Pi  = kernel_f2d_ext(hyper(1),hyper(2),nPi);
            
        %}
    end
    
    if cond(Pi) > 1e+100
        cond_flag = 0;
    end
    
    try
        U = chol(Pi)'*sqrt(exp(hyper(end))); %for convenience, put scale hyperparameter here 
    catch
        chol_flag = 0;
        U=chol(Pi+1e-4*eye(nPi))'*sqrt(exp(hyper(end)));
    end
    P_chol(ind(di)+1:ind(di+1),ind(di)+1:ind(di+1)) = U;
    
end

if ini_flag == 0
    obj = inf;
    return;
end

%R1 = real(triu(qr([Rt(:,1:Nth)*P_chol Rt(:,Nth+1); sqrt(sigma)*eye(Nth) zeros(Nth,1)])));
R1 = real(triu(qr([Rt(:,1:Nth)*P_chol Rt(:,Nth+1);  eye(Nth) zeros(Nth,1)])));
R1 = R1(1:Nth+1,:);

%Ker_matrix = P_chol*P_chol';
Ker_matrix = P_chol*P_chol';
LR1inv = P_chol*eye(Nth)/R1(1:Nth,1:Nth);
cov_matrix = LR1inv*LR1inv';
%mu = LR1inv*R1(1:Nth,Nth+1);

if  cond_flag ~= 1 || chol_flag ~=1
    obj = 1/eps;
else
    %obj = R1(end,Nth+1)^2/sigma + 2*sum(log(abs(diag(R1(1:Nth,1:Nth)))))+ (Ney-Nth)*log(sigma);
    obj = 0.5*R1(end,Nth+1)^2  + sum(log(abs(diag(R1(1:Nth,1:Nth))))) - sum(log(diag(eye(size(Sigma,1))/Sigma^0.5)));
end

if nargout >1
    condNb = cond((R1(1:Nth,1:Nth)'*R1(1:Nth,1:Nth)));
    xest = P_chol/R1(1:Nth,1:Nth)*R1(1:Nth,Nth+1);
end
%%


