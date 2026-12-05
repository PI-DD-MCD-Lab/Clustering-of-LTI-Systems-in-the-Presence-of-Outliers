function w = hyp1f1p(a,b,z)
% tmp=py.scipy.special.hyp1f1(a,b,z); 
% w = cell2mat(cell(tmp.tolist()));
[a,b,z] = expandSizes(ndims(z)+1,a,b,z); 
w = arrayfun(@(x,y,z) hyp1f1_helper(x,y,z), a,b,z); 

function w = hyp1f1_helper(a,b,z)
c = py.complex(py.scipy.special.hyp1f1(a,b,z)); 
w = double(c.real) + 1i*double(c.imag); 
