function [ D ] = make_sys( varargin )
%MAKE_SYS Generate LTI-systems for testing
%   make_sys( n_sys, max_delay, plot_impulse)

% Defaults
n_sys = 1;
max_delay = 5;
plot_impulse = 0;

narg = numel(varargin);
if narg > 2
    plot_impulse = varargin{3};
end
if narg > 1
    max_delay = varargin{2};
end
if narg > 0
    n_sys = varargin{1};
end

C = {};

for i = 1:n_sys
    problem = 1;
    while problem
        C{i} = rss(10);
        C{i} = C{i}/dcgain(C{i});
        bw(i) = bandwidth(C{i});
        problem = ~isfinite(bw(i)) || (max(real(pole(C{i}))) >= -0.05);
    end
end


f = bw*3*2*pi;
D = {};

for i = 1:n_sys
    D{i} = c2d(C{i},1/f(i),'zoh');
    D{i} = balreal(D{i});
    D{i}.Ts = 1;
    D{i}.InputDelay  = 1;
end

if plot_impulse
    figure
    hold on
    cellfun(@(tfn) impulse(tfn,50),D)
    hold off
end

end

