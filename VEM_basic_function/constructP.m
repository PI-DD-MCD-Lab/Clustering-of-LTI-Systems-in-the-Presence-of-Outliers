function Pi = constuctP(kernel,hyper,nPi)

switch upper(kernel)
    
    case 'CS'
        for dk=1:nPi
            for dj=1:nPi
                Pi(dk,dj) = dk*dj*min(dk,dj)/2-min(dk,dj)^3/6;
            end
        end
        
    case 'SE'
        for dk=1:nPi
            for dj=1:nPi
                Pi(dk,dj) = exp(-(dk-dj)^2/(2*hyper(1)^2));
            end
        end
        
        
    case 'DI'
        t=abs(hyper(1)).^(1:nPi);%exp(-beta*[1:nb])
        Pi=diag(t);
        
    case 'SS'
        t=abs(hyper(1)).^(1:nPi);%exp(-beta*[1:nb])
        for dk=1:nPi
            for dj=1:nPi
                Pi(dk,dj) = t(dk)*t(dj)*min(t(dk),t(dj))/2-min(t(dk),t(dj))^3/6;
            end
        end
        
    case 'HF'
        t=abs(hyper(1)).^(1:nPi);%exp(-beta*[1:nb])
        for dk=1:nPi
            for dj=1:nPi
                if mod(dk+dj,2) == 0
                    Pi(dk,dj) = min(t(dk),t(dj));
                else
                    Pi(dk,dj) = -min(t(dk),t(dj));
                end
            end
        end
        
    case 'TC'
        t=abs(hyper(1)).^(1:nPi); %exp(-beta*[1:nb])
        for dk=1:nPi
            for dj=1:nPi
                Pi(dk,dj) =min(t(dk),t(dj));
            end
        end
        
    case 'DC'
        for dk = 1:nPi
            for dj = 1:nPi
                Pi(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj));
            end
        end
        
    case 'NEW3'
        al = exp(hyper(2))*hyper(1);
        be = exp(hyper(2))*sqrt(1-hyper(1)^2);
        ga = 0.5*al;
        theta = acos(2*be/sqrt(4*be^2+4*(al-ga)^2));
        
        for dk = 1:nPi
            for dj = 1:nPi
                Pi(dk,dj) = exp(-al*(dk+dj))*cos(be*(dk-dj))*(exp(2*(al-ga)*min(dk,dj))-1)/(4*be^2*(al-ga))...
                    - exp(-al*(dk+dj))*(exp(2*(al-ga)*min(dk,dj))*sin(2*be*min(dk,dj)+theta-be*(dk+dj)) - sin(theta-be*(dk+dj)) )...
                    /(2*be^2*sqrt(4*be^2+4*(al-ga)^2));
            end
        end
        
end