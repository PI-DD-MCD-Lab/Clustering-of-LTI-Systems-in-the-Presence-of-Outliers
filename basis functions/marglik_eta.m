function [fun_eta] = marglik_eta(hyper, params, k, d)
P=zeros(d,d);

for dk = 1:d
    for dj = 1:d
        P(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj));%* exp(hyper(end));
        %P(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj))* exp(hyper(end));
    end
end


try
    L=chol(P)'* sqrt(exp(hyper(end)));
catch 
    L=chol(P+ 1e-4*eye(d))'* sqrt(exp(hyper(end)));
end

Linvtheta = L\params.Theta.mu(:,k); %inv(L) * params.Theta.mu(:,k);
fun_eta = 2*sum(log(diag(L))) + Linvtheta'*Linvtheta + trace((L*L')\params.Theta.Sigma(:,:,k)); %Tr(ABC) = Tr(BCA) = Tr(CAB), 

% P=zeros(d,d);
% kth = params.kernel_selected_all(k);
% switch params.kernel_class{kth}
%     case 'DC'
%         for dk = 1:d
%             for dj = 1:d
%                 P(dk,dj) = abs(hyper(1))^((dk+dj)/2)*hyper(2)^(abs(dk-dj));% * exp(hyper(end));
%             end
%         end
%         
%      case 'TC'
%             t=abs(hyper(1)).^(1:d); %exp(-beta*[1:nb])
%             for dk=1:d
%                 for dj=1:d
%                     P(dk,dj) =min(t(dk),t(dj));% * exp(hyper(end));
%                 end
%             end         
% 
%     case 'SS'
%         t=abs(hyper(1)).^(1:d);%exp(-beta*[1:nb])
%         for dk=1:d
%             for dj=1:d
%                 P(dk,dj) = t(dk)*t(dj)*min(t(dk),t(dj))/2-min(t(dk),t(dj))^3/6;% * exp(hyper(end));
%             end
%         end
% end
% 
% try
%     L=chol(P)'* sqrt(exp(hyper(end)));
% catch 
%     L=chol(P+ 1e-4*eye(d))'* sqrt(exp(hyper(end)));
% end
% 
% Linvtheta = L\params.Theta(:,k); %inv(L) * params.Theta(:,k);
% fun_eta = 2*sum(log(diag(L))) + Linvtheta'*Linvtheta + trace((L*L')\params.Cov(:,:,k)); %Tr(ABC) = Tr(BCA) = Tr(CAB), 

end