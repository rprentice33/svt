function [FCD]=calc_FCD(rho, rhoc, rhof)
FCD = zeros(length(rho),1);
for i=1:length(rho)
    if rho(i)>=rhoc(i)
        FCD(i)=1;
    elseif rho(i)<=rhof(i)
        FCD(i)=0;
    else
        %FCD(i)=(1/rho(i)-1/rhof(i))/(1/rhoc(i)-1/rhof(i));
        FCD(i)=((rhoc(i)*rhof(i)/rho(i))-rhoc(i))/(rhof(i)-rhoc(i));
    end
    %FCD(i)=(1/rho(i)-1/rhof(i))*(1/rhoc(i)-1/rhof(i))^-1;
end
end