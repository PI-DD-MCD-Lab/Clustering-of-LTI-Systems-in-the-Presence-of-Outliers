x= .0001:.0001:.1;
figure(11)
plot(x, [lognpdf(x,0,10); inversegampdf(x,0.05,0.001)])