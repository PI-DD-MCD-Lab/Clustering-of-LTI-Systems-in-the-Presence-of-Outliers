
% function L = Ltc(alpha, n)
% L = inv(Ctc(alpha, n));
% end


function L = Ltc(alpha, n)
L = Ldc([alpha(1), alpha(2), sqrt(alpha(2))], n);
end
