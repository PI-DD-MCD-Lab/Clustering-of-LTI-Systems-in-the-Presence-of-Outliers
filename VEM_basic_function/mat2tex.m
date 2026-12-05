function mat2tex(M, prec, leg)
if nargin<3 
    leg={}; 
    
    if nargin<2
        prec = 3;
    end
end
s='\n';
for ii = 1:size(M, 1)
    if ~isempty(leg)
        s = [s leg{ii} ' & ']; 
    end
    s = [s sprintf(['%.' sprintf('%i', prec) 'f & '], M(ii,:))];
    s(end-1:end) = [];
    s = [s '\\\\\n'];
end
s(end-5:end-2) = [];
fprintf(s); 