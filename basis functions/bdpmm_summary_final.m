%function [K_repmc,l_i_repmc,AMI_score_repmc,FIT_repmc] = bdpmm_summary(labels_true,N,K_true,n,Theta_temp,params,theta_flag)
function [para_temp] = bdpmm_summary_final(labels_true,N,K_true,n,Theta_temp,paramsl,paramsTheta,theta_flag,burn_in)

%labels_true= [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6,7,7,8,8,9,9,10,10,11,11,12,12]';
%mc = size(params_mc,2);
%N = size(params_mc(1).params.l_all_it,1); 
%repnum = size(l_all_mc{1,1},2);
%K_true = 12;
%flag_relabel = 1;
%n=40;

%l_all=zeros(N,mc);
%for repmc=1:mc 
    %l_all_it= params_mc(repmc).params.l_all_it; 
    %params = params_mc(repmc).params
    l_all_it= paramsl.l_all_it; 
    %l_all_it = l_all_it(:,burn_in+1:end);

    % {
    repnum = size(l_all_it,2);
    %% relabelling or not
 
    %if flag_relabel==1 % relabelling
    for it = 1:repnum
        %{
        z_old = l_all_it(:,it);
        z_new = l_all_it(:,it);
        K=max(z_old);
        for j=1:N
            if j==1
                if z_old(j)~=1
                    z_new(z_old==1) = K+j;
                    %z_new(j) = 1;
                    z_new(z_old==z_old(j)) = 1;
                    %z_old_1 = z_old(j);
                end
            else

                A = find(z_new(j)==z_new(1:j-1));

                if isempty(A) 
                    num_new = max(z_new(1:j-1))+1;

                    %B = find(z_new==z_new(num_new)); 
                    B = find(z_new== num_new); 
                    if isempty(B)
                        z_new(z_new==z_new(j)) = num_new ;
                    else
                        index = z_new ==num_new;

                        z_new( index ) = K+j;
                        z_new(z_new==z_new(j)) = num_new ;                
                    end


                end


            end

        end
        l_all_it(:,it) = z_new;
        %}
        z_new = l_all_it(:,it);
        [~,~,l_all_it(:,it)] = unique(z_new,'stable');
    end 
        %}
    %end
     
    %l_i_select = l_all_it;
    l_i = mode(l_all_it,2); 
    %l_i_mode = l_i;
    
    % 1
    %{
    K = max(l_i);
    Ns = zeros(K,1);
    for j=1:N  
       select = l_i(j);
       Ns(select) = Ns(select)+1;
    end    
    l_ini = l_i;
    K_ini = K;
    num0 = [];
    flag_num0 = 0;
    for j=1:K_ini
        if Ns(j)==0
           l_i(l_ini>=j) = l_i(l_ini>=j)-1;
           num0 = [num0 K];
           K = K-1;
           %num0 = num0 + 1;
           flag_num0 = 1;
        end
    end   
    Ns = Ns(Ns~=0);
    %}

    % 2
   [~, ~, l_i] = unique(l_i,'stable');
    K = max(l_i);
%     for k=1:K
%         index = find(l_i==k);
%         Ns(k) = size(index,1);
%     end    
    %  
    K_repmc = K; 
    l_i_repmc = l_i; 
    AMI_score_repmc = AMI(labels_true ,l_i); 

    para_temp.K_repmc = K_repmc;
    para_temp.l_i_repmc = l_i_repmc;
    para_temp.AMI_score_repmc = AMI_score_repmc;

end