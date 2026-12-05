function [ D ] = make_sys2( varargin )
%MAKE_SYS Generate LTI-systems for testing
%   make_sys( numSys, order, maxPoleDist, plotImpulse)

% Defaults
numSys = 1;
order = 30;
plotImpulse = 0;
maxPoleDist = 0.95; 

narg = numel(varargin);
if narg > 3
    plotImpulse = varargin{4};
end
if narg > 2
    maxPoleDist = varargin{3};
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


for ii = 1:numSys
    ii
    P=2;%poles check
    while P>0.95  % Sufficiently stable system
        try
            bw=inf;
            while isinf(bw)||isnan(bw) % finite bandwidth of generated system
                mc = rss(30,1,1);
                mc.d=0;
                bw = bandwidth(mc);
            end
            f = bw*3*2*pi;
            md = c2d(mc,1/f,'zoh');
            D{ii} = idpoly(md);
            %P = max(abs(eig(md.a)));
            P = max(abs(roots(D{ii}.f)));
            D{ii}.Ts = 1;

        catch
            P = 2;
        end
    end
end

if plotImpulse
    figure
    hold on
    cellfun(@(tfn) impulse(tfn,50),D)
    hold off
end
assert(all(cellfun(@isstable, D))); 

end

