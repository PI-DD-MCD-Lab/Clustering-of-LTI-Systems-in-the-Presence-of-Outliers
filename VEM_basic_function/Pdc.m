
function P = Pdc(alpha,n) 
id = 1:n; 
P = exp(alpha(1)) * alpha(2).^abs(bsxfun(@plus, id, id')/2) ...
                        .* alpha(3).^abs(bsxfun(@minus, id, id'));
end
