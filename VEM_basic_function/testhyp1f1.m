a = 20.5+1e-6*1i; b = real(a)+0.1; z = linspace(-1000,500, 1000);
% profile on
tic
ht = 0*z;
% ht = hyp1f1p(a,b,z); 
% ht2 = hyp1f1_taylor(a,b,z, 1e-1);
toc
tic
ht2 = (hyp1f1g(a,b,z, 1e-15));
toc
tic
h = hyp1f1(a,b,z); 
toc

% h = imag(h);
% ht2 = imag(ht2); 
% profile viewer
figure(1)
semilogy(z, abs((h-ht)./h),z, abs((h-ht2)./h),  z, ones(size(z))*1e-5, 'r--')%
% figure, semilogy(z, h, '-', z, abs(ht), '--', z, abs(ht2), ':', 'linewidth', 3); 

% clf(figure(2))
% ax(1)=subplot(211);
% semilogy(z, [abs([h])], '.', 'markersize', 10), hold on, semilogy(z, [abs([ht2])], '.', 'markersize', 6)
% ax(2)=subplot(212);
% plot(z, [angle([h])], '.', 'markersize', 10), hold on, plot(z, [angle([ht2])], '.', 'markersize', 6)
% linkaxes(ax,'x'); 