function [ D ] = make_sys3( varargin )
%MAKE_SYS Generate LTI-systems for testing
%   make_sys( numSys, order, maxPoleDist, plotImpulse)

% Defaults
numSys = 100;
order = 30;
plotImpulse = false;
maxPoleDist = 0.95; 
minPoleDist = 0.4; 

narg = numel(varargin);
if narg > 4
    plotImpulse = varargin{5};
end
if narg > 3
    maxPoleDist = varargin{4};
end
if narg > 2
    minPoleDist = varargin{3};
end
if narg > 1
    order = varargin{2};
end
if narg > 0
    numSys = varargin{1};
end

C = cell(numSys, 1);
D = cell(numSys, 1); 

% for ii = 1:numSys
%     if ii == 11
%         sin(1);
%     end
%     largePoles = true; 
%     while largePoles
%         try
%             infiniteBW = true;
%             while infiniteBW
%                 C{ii} = rss(order);
%                 bw(ii) = bandwidth(C{ii});
%                 infiniteBW = ~isfinite(bw(ii));
%             end
% 
%             f(ii) = bw(ii)*3*2*pi;
%             D{ii} = idpoly((c2d(C{ii}, 1/f(ii), 'zoh'))); 
%             D{ii}.Ts = 1;
%             D{ii}.InputDelay = 1; 
%             largePoles = ( max(abs(pole(D{ii}))) > maxPoleDist);
%             max(abs(pole(D{ii})));
%         catch
%             largePoles = true;
%         end
%     end
%         
%         
% end

nRepeat = 0; 
for ii = 1:numSys
%     ii
    repeat = true;
    while repeat
    %     P=2;%poles check
        rz = minPoleDist + (maxPoleDist - minPoleDist)*rand(order/2,1);
        az = pi*rand(order/2,1); 
        z = rz.*exp(1i*az);
        z = [z; conj(z)]; 
        rp = minPoleDist + (maxPoleDist - minPoleDist)*rand(order/2,1);
        ap = pi*rand(order/2,1);
        p = rp.*exp(1i*ap); 
        p = [p; conj(p)]; 
        k = exp(6*rand - 3); 

        D{ii} = idss(zpk(z,p,k,1)); 

        repeat = (norm(D{ii})>500);
        if repeat
            norm(D{ii})
            nRepeat = nRepeat + 1;
        end
    end
%     while P>0.95  % Sufficiently stable system
%         try
%             bw=inf;
%             while isinf(bw)||isnan(bw) % finite bandwidth of generated system
%                 mc = rss(30,1,1);
%                 help 
%                 mc.d=0;
%                 bw = bandwidth(mc);
%             end
%             f = bw*3*2*pi;
%             md = c2d(mc,1/f,'zoh');
%             D{ii} = idpoly(md);
%             %P = max(abs(eig(md.a)));
%             P = max(abs(roots(D{ii}.f)));
%             D{ii}.Ts = 1;
% 
%         catch
%             P = 2;
%         end
%     end
end
% nRepeat

if plotImpulse
    figure
    hold on
    cellfun(@(tfn) impulse(tfn,50),D)
    hold off
end
assert(all(cellfun(@isstable, D))); 

end

