%% Load Data
radius = 200;
subbasin = "Kings";
external_path = "/Users/rprentic/Desktop/SVT/data/"+ subbasin + "/Model";

%% Load Data
data = load("Data/" + subbasin + "/well_above_avg_"+radius+".csv",'-ascii');
x_data_a=data(:,1); y_data_a=data(:,2);
FCD_data_a=data(:,3);

%load res data

res_data_a =load("Data/" + subbasin + "/res_above_avg_"+radius+".csv",'-ascii');
x_res_a=res_data_a(:,1); y_res_a=res_data_a(:,2);
res_a = res_data_a(:,3);

%load interpolation_parameters
bilinear_model_above =load("Data/" + subbasin + "/bilinear_model_above_"+radius+".csv",'-ascii');

xybounds = load("Data/" + subbasin + "/xybounds.csv", 'ascii');
%load interpolation_parameters

%load interpolation_parameters
bilinear_model_below =load("Data/" + subbasin + "/bilinear_model_below_"+radius+".csv",'-ascii');

data = load("Data/" + subbasin + "/well_below_avg_"+radius+".csv",'-ascii');
x_data_b=data(:,1); y_data_b=data(:,2);
FCD_data_b=data(:,3);

%load res data

res_data_b =load("Data/" + subbasin + "/res_below_avg_"+radius+".csv",'-ascii');
x_res_b=res_data_b(:,1); y_res_b=res_data_b(:,2);
res_b = res_data_b(:,3);

% load all resistivity data
all_data = load("Data/" + subbasin + "/data_resistivity.csv", 'ascii');
x_all=all_data(:,1); y_all=all_data(:,2); z_all=all_data(:,3);
res_all = all_data(:,4);
res_all(res_all>250)=250;

bilinear_model_all =load("Data/" + subbasin + "/bilinear_model_all_"+radius+".csv",'-ascii');

% Set up the grid
dx=500; dz=10;
dx=500;
xmin = min(x_all)-2.5*dx;xmax=max(x_all)+2.5*dx;ymin=min(y_all)-2.5*dx; ymax=max(y_all)+2.5*dx;
%xmin = min(x_res)-2.5*dx;xmax=max(x_res)+2.5*dx;ymin=min(y_res)-2.5*dx; ymax=max(y_res)+2.5*dx;
xgv=xmin:dx:xmax; ygv=ymin:dx:ymax; 
[x_grid,y_grid] =meshgrid(xgv,ygv);
mx=length(xgv); my=length(ygv); 
m0=mx*my; m = 2*m0;
xgv=reshape(x_grid,[m0,1]); ygv=reshape(y_grid,[m0,1]);

%xmin = min(x_res_b)-2.5*dx;xmax=max(x_res_b)+2.5*dx;ymin=min(y_res_b)-2.5*dx; ymax=max(y_res_b)+2.5*dx;
xgv_b=xmin:dx:xmax; ygv_b=ymin:dx:ymax; 
[x_grid_b,y_grid_b] =meshgrid(xgv_b,ygv_b);
mx_b=length(xgv_b); my_b=length(ygv_b); 
m0_b=mx_b*my_b; m_b = 2*m0_b;
xgv_b=reshape(x_grid_b,[m0_b,1]); ygv_b=reshape(y_grid_b,[m0_b,1]);


%sig2_file = load("Models/sig2_FCD_above_100.mat");
%sig2 = sig2_file.sig2((1:m));

shat_file = load("Data/" + subbasin +'/Model/FCD_above_'+radius+'.mat');
s_hat_above = shat_file.s_hat((1:m));

shat_file = load("Data/" + subbasin +'/Model/FCD_below_'+radius+'.mat');
s_hat_below = shat_file.s_hat((1:m_b));

wt = load("Data/" + subbasin + "/watertable.csv",'-ascii');
x_wt = wt(:,1); y_wt=wt(:,1); z_wt=wt(:,3);

DOI = load("Data/" + subbasin + "/DOI.csv",'-ascii');
x_DOI = DOI(:,1); y_DOI=DOI(:,2); z_DOI=DOI(:,3);


% %%
% invR = (1./R)';
% sumR = sum(invR);

%R2 = 1-sum((FCD_data_a-FCD_a).^2)/sum((FCD_data_a-mean(FCD_data_a)).^2)
%top = dot(((FCD_data_a-FCD_a).^2),(invR/sumR))
%bot = dot(((FCD_data_a-mean(FCD_data_a)).^2),(invR/sumR))

%1-top/bot
%% get RPT parameters
s_above = reshape(s_hat_above, [my, mx, 2]);
s_ca = reshape(s_above(:,:,1), [m0,1]);
s_fa = reshape(s_above(:,:,2), [m0,1]);
rho_coarse_a = exp(s_ca);
rho_fine_a = exp(s_fa);

s_below = reshape(s_hat_below, [my_b, mx_b, 2]);
s_cb = reshape(s_below(:,:,1), [m0_b,1]);
s_fb = reshape(s_below(:,:,2), [m0_b,1]);
rho_coarse_b = exp(s_cb);
rho_fine_b = exp(s_fb);

tempca = [xgv, ygv, rho_coarse_a];
tempcb = [xgv_b, ygv_b, rho_coarse_b];
tempfa = [xgv, ygv, rho_fine_a];
tempfb = [xgv_b, ygv_b, rho_fine_b];




writematrix(tempca, fullfile(external_path, "ca_" + radius +".csv"))
writematrix(tempcb, fullfile(external_path, "cb_" + radius +".csv"))
writematrix(tempfa, fullfile(external_path, "fa_" + radius +".csv"))
writematrix(tempfb, fullfile(external_path, "fb_" + radius +".csv"))
%% 
figure(1)
histogram(rho_coarse_a-rho_fine_a)

%% figure 1
figure (1)
hold on
histogram(rho_coarse_a, 'FaceColor', "red")
h = histogram(rho_fine_a, 'FaceColor', 'blue');
%h.NumBins = 20;
ax = h.Parent;   % Important
set(ax, 'XTick', 0:5:80)
set(gca,'xscale','log')
hold off


%% interpolate RPT parameters to well locations
index = bilinear_model_above(:,1:4); weights = bilinear_model_above(:,5:8);
rhocm = rho_coarse_a(index).*weights;
rhofm= rho_fine_a(index).*weights;
rhoc_a = sum(rhocm, 2);
rhof_a = sum(rhofm, 2);

index = bilinear_model_below(:,1:4); weights = bilinear_model_below(:,5:8);
rhocm = rho_coarse_b(index).*weights;
rhofm= rho_fine_b(index).*weights;
rhoc_b = sum(rhocm, 2);
rhof_b = sum(rhofm, 2);

%solve for FCD based on res at well locations

FCD_a = calc_FCD(res_a, rhoc_a, rhof_a)
figure(2)
subplot(131)
scatter(x_data_a, y_data_a, 100, FCD_data_a, 'filled')
colormap redblue;
colorbar
title("Well %coarse")

subplot(132)
scatter(x_data_a, y_data_a, 100, FCD_a, 'filled')
colormap redblue;
colorbar
clim([0,1])
title("Resistivity %coarse")

subplot(133)
scatter(x_data_a, y_data_a, 100, FCD_a-FCD_data_a, 'filled')
colormap redblue;
colorbar
clim([-0.5 0.5])
title("Residual")

figure(3)
h = histogram(orth(FCD_data_a-FCD_a));
h.NumBins = 15
title("%coarse well - %coarse resistivity")

%% figure 3 res vs. coarse based on res at wells

figure(3)
scatter(x_data_a, y_data_a, 100, FCD_a, 'filled')
xlabel("X (meters)")
ylabel("Y (meters)")
colormap redblue;
clim([0 1])
colorbar
%title("Resistivity (ohm-m)")


%% solve for FCD from resistivity data

% 
index = bilinear_model_all(:,1:4); weights = bilinear_model_all(:,5:8);
rhocm = rho_coarse_a(index).*weights;
rhofm= rho_fine_a(index).*weights;
rhoc_a = sum(rhocm');
rhof_a = sum(rhofm');

rhocm = rho_coarse_b(index).*weights;
rhofm= rho_fine_b(index).*weights;
rhoc_b = sum(rhocm');
rhof_b = sum(rhofm');
%calc FCD old
rhoc_olda =47; rhof_olda= 12;
FCD_old = calc_FCD(res_all, rhoc_olda * ones(length(res_all), 1), rhof_olda * ones(length(res_all), 1));

% %% solve for FCD 
FCD = 100*ones(length(x_all),1);
xy = unique([x_all, y_all], 'rows');
FCD = 100*ones(length(x_all),1);
% 
for i=1:length(xy)
    xt=xy(i,1); yt=xy(i,2);
    dist=sqrt((x_wt-xt).^2+(y_wt-yt).^2);
    wt_depth=mean(z_wt(dist==min(dist)));
    x_index=find(x_all==xt); y_index=find(y_all==yt);
    index=intersect(x_index, y_index);
    rest = res_all(index);
    zt = z_all(index);
    index_a = find(zt<=wt_depth); index_b=find(zt>wt_depth);
    FCD_a = calc_FCD(rest(index_a), rhoc_a(i)*ones(length(index_a),1), rhof_a(i)*ones(length(index_a),1));
    FCD_b = calc_FCD(rest(index_b), rhoc_b(i)*ones(length(index_b),1), rhof_b(i)*ones(length(index_b),1));
    FCD(index(index_a))= FCD_a;
    FCD(index(index_b))= FCD_b;
end

% %% solve for FCD with old RPT
FCD_old = 100*ones(length(x_all),1);
xy = unique([x_all, y_all], 'rows');
rhoc_olda =47; rhof_olda= 12;
rhoc_oldb = 19; rhof_oldb = 8;
for i=1:length(xy)
    xt=xy(i,1); yt=xy(i,2);
    dist=sqrt((x_wt-xt).^2+(y_wt-yt).^2);
    wt_depth=mean(z_wt(dist==min(dist)));
    x_index=find(x_all==xt); y_index=find(y_all==yt);
    index=intersect(x_index, y_index);
    rest = res_all(index);
    zt = z_all(index);
    index_a = find(zt<=wt_depth); index_b=find(zt>wt_depth);
    FCD_a = calc_FCD(rest(index_a), rhoc_olda*ones(length(index_a),1), rhof_olda*ones(length(index_a),1));
    FCD_b = calc_FCD(rest(index_b), rhoc_oldb*ones(length(index_b),1), rhof_oldb*ones(length(index_b),1));
    FCD_old(index(index_a))= FCD_a;
    FCD_old(index(index_b))= FCD_b;
end% %% solve for FCD 
%FCD = 100*ones(length(x_res),1);


%% get FCD data between depths

xy = unique([x_all, y_all], 'rows');
FCD_lay = 0*ones(length(xy),1);
FCD_layold = 100*ones(length(xy),1);
res_lay = 100*ones(length(xy),1);

zmin = 0; zmax = 15; 
for i=1:length(xy)
    xt=xy(i,1); yt=xy(i,2);
    x_index=find(x_all==xt); y_index=find(y_all==yt);
    index=intersect(x_index, y_index);
    zt = z_all(index);
    ind1 = find(zt>=zmin); ind2 = find(zt<zmax); indz=intersect(ind1, ind2);
    %get layer thickness
    thickness=length(indz);
    if indz(1)==1
        thickness(1)=zt(indz(1));
    else
        thickness(1)= zt(indz(1))-zt(indz(1)-1);
    end
    for j=2:length(indz)
        thickness(j)= zt(indz(j))-zt(indz(j-1));
    end
    FCDt = FCD(index);
    rest = res_all(index);
    FCDt_old = FCD_old(index);
    FCD_lay(i) = dot(FCDt(indz), thickness)/sum(thickness);
    %FCD_lay(i) = FCDt(indz);
    res_lay(i) = dot(rest(indz), thickness)/sum(thickness);
    FCD_layold(i) = dot(FCDt_old(indz), thickness)/sum(thickness);
end
points = [xy, FCD_lay];
writematrix(points, fullfile(external_path,"/FCDnew_points.csv"));

points = [xy, res_lay];
writematrix(points, fullfile(external_path,"/FCDres_points.csv"));

points = [xy, FCD_layold];
writematrix(points, fullfile(external_path,"/FCDold_points.csv"));
%%
10 < mean(z_wt)
%% get average FCD and res above the water table

FCD_above = -999*ones(length(xy),1);
FCD_below = -999*ones(length(xy),1);
res_above = -999*ones(length(xy),1);
res_below = -999*ones(length(xy),1);

for i=1:length(xy)
    xt=xy(i,1); yt=xy(i,2);
    x_index=find(x_all==xt); y_index=find(y_all==yt);
    index=intersect(x_index, y_index);
    zt = z_all(index);
    dist=sqrt((x_wt-xt).^2+(y_wt-yt).^2);
    wt_depth=mean(z_wt(dist==min(dist)));
    
    dist=sqrt((x_DOI-xt).^2+(y_DOI-yt).^2);
    DOI_depth=mean(z_DOI(dist==min(dist)));
    % get average above water table
    min_depth = min([DOI_depth, wt_depth]);
    if min_depth < 2
        min_depth = 2.1;
    end
    ind1 = find(zt>=0); ind2 = find(zt<min_depth); indz=intersect(ind1, ind2);
    %get layer thickness
    thickness=length(indz);
    if indz(1)==1
        thickness(1)=zt(indz(1));
    else
        thickness(1)= zt(indz(1))-zt(indz(1)-1);
    end
    for j=2:length(indz)
        thickness(j)= zt(indz(j))-zt(indz(j-1));
    end
    FCDt = FCD(index);
    rest = res_all(index);
    FCD_above(i) = dot(FCDt(indz), thickness)/sum(thickness);
    res_above(i) = dot(rest(indz), thickness)/sum(thickness);
     
    % get average below water table
    ind1 = find(zt>=wt_depth); ind2 = find(zt<DOI_depth); indz=intersect(ind1, ind2);
    %get layer thickness
    thickness=length(indz);
    if ~isempty(indz)
        if indz(1)==1
            thickness(1)=zt(indz(1));
        else
            thickness(1)= zt(indz(1))-zt(indz(1)-1);
        end
        for j=2:length(indz)
            thickness(j)= zt(indz(j))-zt(indz(j-1));
        end
        FCDt = FCD(index);
        rest = res_all(index);
        FCD_below(i) = dot(FCDt(indz), thickness)/sum(thickness);
        res_below(i) = dot(rest(indz), thickness)/sum(thickness);
    end  
end

points = [xy, FCD_above];
writematrix(points, fullfile(external_path,"/FCDabove.csv"));

points = [xy, res_above];
writematrix(points, fullfile(external_path,"/resabove.csv"));

points = [xy, FCD_below];
writematrix(points, fullfile(external_path,"/FCDbelow.csv"));

points = [xy, res_below];
writematrix(points, fullfile(external_path,"/resbelow.csv"));
%%
figure(1)
colormap redblue
subplot(121)
scatter(xy(:,1), xy(:,2), [], FCD_above)
colorbar 

subplot(122)
scatter(xy(:,1), xy(:,2), [], res_lay)
colorbar
clim([0, 50])

%%

pc=reshape(rho_coarse_a,[my, mx]);
pf=reshape(rho_fine_a,[my, mx]);
figure(2)
colormap redblue
subplot(121)
image(xgv, ygv, pc','CDataMapping','scaled')
%clim([30,100])
colorbar

subplot(122)

image(xgv, ygv, pf','CDataMapping','scaled')
colorbar


%% 
% z_lay = unique(z_res); z_lay = z_lay(2);
% index = find(z_res==z_lay);

figure(3)
%res measuremnts
% colormap turbo
% scatter(x_res(index)-min(x_res), y_res(index)-min(y_res), [], res(index), 'filled')
% set(gca,'ColorScale','log')
% xlabel('X (meters)')
% ylabel('Y (meters)')
% colorbar

%%coarse
hold on
subplot(121)
scatter(xy(:,1), xy(:,2), [], FCD_lay*100, 'filled')
%scatter(x_data_a, y_data_a,10000, 'black')
%scatter(x_data_a, y_data_a, 50, 'filled', 'black')
xlabel('X (meters)')
ylabel('Y (meters)')
colormap redblue;
colorbar
hold off

subplot(122)
scatter(xy(:,1), xy(:,2), [], FCD_layold*100, 'filled')
%scatter(x_data_a, y_data_a,10000, 'black')
%scatter(x_data_a, y_data_a, 50, 'filled', 'black')
xlabel('X (meters)')
ylabel('Y (meters)')
colormap redblue;
colorbar




%% plot
figure(4)
subplot(121)
scatter(xy(:,1), xy(:,2), [], FCD_lay)
colormap redblue;
colorbar

subplot(122)
scatter(xy(:,1), xy(:,2), [], FCD_layold)
colormap redblue;
colorbar



%% interpolate
dx = 200;
xgv1=xmin:dx:xmax; ygv1=ymin:dx:ymax;
mx = length(xgv1); my = length(ygv1);
[x_grid,y_grid] =meshgrid(xgv1,ygv1);
xgv1=reshape(x_grid,[mx*my,1]); ygv1=reshape(y_grid,[mx*my,1]);
Xi= [xgv1, ygv1];
FCD_temp=inv_dist_interp(Xi, xy, FCD_lay);
FCD_tempold=inv_dist_interp(Xi, xy, FCD_layold);
%FCD_temp(FCD_temp>1)= NaN;
%FCD_tempold(FCD_tempold>1)= NaN;
temp = [xgv1, ygv1, FCD_temp];
tempold = [xgv1, ygv1, FCD_tempold];


writematrix(temp, "Data/FCD_new.csv")
writematrix(tempold, "Data/FCD_old.csv")

figure(5)
subplot(121)
colormap redblue
scatter(xgv1,ygv1, [6], FCD_temp, "filled");
clim([0,1])
colorbar;

subplot(122)
colormap redblue
scatter(xgv1,ygv1, [6], FCD_tempold, "filled");
clim([0,1])

%% get clarklind parameters
x = 47607; y=-199565;
indx=find((xgv-x) == min(abs(xgv-x))); indy=find((abs(ygv-y)) == min(abs(ygv-y)));
ind = intersect(indx, indy);
rho_coarse_a(ind)
rho_fine_a(ind)

figure(8)
hold on
scatter(xgv, ygv)
scatter(x, y)
scatter(xgv(ind), ygv(ind))
hold off
%% calculate percent difference
 
% ypred_b = calc_FCD_at_well(rho_coarse_b, rho_fine_b, res_data_b, bilinear_model_b, invdist_model_b);
% ypred_a = calc_FCD_at_well(rho_coarse_a, rho_fine_a, res_data_a, bilinear_model_a, invdist_model_a);
% ypred_b_old = calc_FCD_at_well(rhoc_oldb*ones(14000,1), rhof_oldb*ones(14000,1), res_data_b, bilinear_model_b, invdist_model_b);
% ypred_a_old = calc_FCD_at_well(rhoc_olda*ones(14000,1), rhof_olda*ones(14000,1), res_data_a, bilinear_model_a, invdist_model_a);
% 
% inv_dist = invdist_model_a.inv_dist;
% index_dist = invdist_model_a.index_dist;
% res_t = res_a(index_dist).*(1./inv_dist);
% res_tt = sum(res_t')./sum((1./inv_dist)');
% res_above=res_tt';
% 
% inv_dist = invdist_model_b.inv_dist;
% index_dist = invdist_model_b.index_dist;
% res_t = res_a(index_dist).*(1./inv_dist);
% res_tt = sum(res_t')./sum((1./inv_dist)');
% res_below=res_tt'; 
% 
% total = 0;
% for i = 1:length(FCD_data_b)
%     total = total + abs(FCD_data_b(i)-ypred_b(i));
% end
% 
% avg = total/length(FCD_data_b)
% 
% figure(9)
% colormap turbo
% subplot(121)
% hold on
% title("Spatially Varying Rock Physics Transform")
% %scatter(FCD_data_b, ypred_b, [], res_below, 'filled')
% scatter(FCD_data_a, ypred_a, [], res_above, 'filled')
% plot([0,1],[0,1], 'black')
% ylabel("%coarse predict")
% xlabel("%coarse well")
% colorbar
% axis equal
% hold off
% 
% subplot(122)
% hold on
% title("Single Rock Physics Transform")
% %scatter(FCD_data_b, ypred_b_old, [], res_below, 'filled')
% scatter(FCD_data_a, ypred_a_old, [], res_above, 'filled')
% plot([0,1],[0,1], 'black')
% ylabel("%coarse predict")
% xlabel("%coarse well")
% axis equal
% colorbar
% hold off
% %%
% figure (11)
% histogram(res_b)


function FCD=inv_dist_interp(X1, X2, FCD_all)
max_points=2;
 [Idx, D] = rangesearch(X2, X1, 800);
 FCD = 100*ones(length(X1),1);
 for j = 1:length(Idx)
    Idx_t = cell2mat(Idx(j)); D_t = cell2mat(D(j)); 
    if length(Idx_t)>= max_points
        temp = sortrows([Idx_t', D_t']);
        index_dist=temp(1:max_points, 1); inv_dist=temp(1:max_points,2);
        FCD_t = FCD_all(index_dist).*(1./inv_dist);
        FCD(j) = sum(FCD_t')./sum((1./inv_dist)');
    end
 end
end

