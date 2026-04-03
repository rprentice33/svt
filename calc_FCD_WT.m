function [xy, FCD] = calc_FCD_WT(wt, data, res_boolean, rho_coarse, rho_fine, bilinear_model, invdist_model)
    x_wt = wt(:,1); y_wt=wt(:,1); z_wt=wt(:,3)/3.28084;
    xd=data(:,1); yd=data(:,2); zd=data(:,3);
    wt_depth = ones(length(xd),1);
    xy=unique(data(:,[1 2]), 'rows');
    length(xy)
    for i=1:length(xy)
        xp=xy(i,1); yp=xy(i,2);
        dist=sqrt((x_wt-xp).^2+(y_wt-yp).^2);
        wt_depth(i)=mean(z_wt(dist==min(dist)));
    end

    if res_boolean
        index = bilinear_model(:,1:4); weights = bilinear_model(:,5:8);
        res=data(:,4);
        res(res>250)=250;
        rhocm = rho_coarse(index).*weights;
        rhofm= rho_fine(index).*weights;
        rhoc = sum(rhocm');
        rhof = sum(rhofm');
        FCD_all = calc_FCD(res, rhoc, rhof);
    else
        FCD_all = data(:,4);
    end
    FCD =ones(length(xy),1);
    for i=1:length(xy)
        index_tx= find(data(:,1)==xy(i,1)); index_ty=find(data(:,2)==xy(i,2));
        index_t = intersect(index_tx, index_ty);
        FCD_temp=FCD_all(index_t);
        index_t2=find(zd(index_t)<wt_depth(i));
        if length(index_t2)==0
            index_t2=find(zd(index_t)<min(zd(index_t))+5);
        end
        FCDt=FCD_temp(index_t2);
        z_temp=zd(index_t); zt=z_temp(index_t2);
        thickness=ones(length(zt),1); thickness(1)=zt(1);
        for j=2:length(zt)
            thickness(j)=zt(j)-zt(j-1);
        end
        FCD(i)=dot(FCDt, thickness)/sum(thickness);
    end

end