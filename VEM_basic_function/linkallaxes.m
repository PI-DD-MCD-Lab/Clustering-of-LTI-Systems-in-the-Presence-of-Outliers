function linkallaxes(fig, axesdirs)
if nargin < 2
    axesdirs = 'x';
    if nargin < 1
        fig = gcf; 
    end
end
children = get(fig, 'children'); 
ax = []; 
for ii = 1:length(children)
    if isa(children(ii), 'matlab.graphics.axis.Axes')
        ax(end+1) = children(ii); 
    end
end
if sum(10.^(3:-1:-1).*(version('-release') - '2014b')) <  0
    warning('Old matlab version unsupported for linkallaxes'); 
end
linkaxes(ax, axesdirs); 