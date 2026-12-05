% k = ;
a = 20*rand(500,1)+1e-7*randn(500,1)*1i;
b = 0.5*rand(500,1)+1e-7*randn(500,1)*1i + a;
z = 150*randn(500,1); 

% a = 20*ones(500,1);
% b = 0.1*ones(500,1)+a; 

% a = a
h = hyp1f1(a,b,z);
ht = hyp1f1g(a,b,z,1e-15); 
tmp=(abs((h-ht)./ht));
[~, idx] = sort(tmp)
bad = [a(idx(end-4:end)), b(idx(end-4:end)), z(idx(end-4:end))];
[tmp(idx(end-4:end)) bad]

% figure
clf(figure(1))
ax(1)=subplot(211);
semilogy(z, [abs([h])], '.', 'markersize', 10), hold on, semilogy(z, [abs([ht])], '.', 'markersize', 7)
ax(2)=subplot(212);
plot(z, [angle([h])], '.', 'markersize', 10), hold on, plot(z, [angle([ht])], '.', 'markersize', 7)
linkaxes(ax,'x'); 