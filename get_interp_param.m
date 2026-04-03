%% Load Data
radius = ['200'];
subbasin = "Kings";
data = load("Data/" + subbasin + "/well_above_avg_"+ radius +".csv",'-ascii');
x_dataa=data(:,1); y_dataa=data(:,2);
FCD_dataa=data(:,3);

data = load("Data/" + subbasin + "/well_below_avg_"+ radius +".csv",'-ascii');
x_datab=data(:,1); y_datab=data(:,2);
FCD_datab=data(:,3);

%load res data

res_data =load("Data/" + subbasin + "/res_above_avg_"+ radius +".csv",'-ascii');
x_resa=res_data(:,1); y_resa=res_data(:,2);
resa = res_data(:,3);

res_data =load("Data/" + subbasin + "/res_below_avg_"+ radius +".csv",'-ascii');
x_resb=res_data(:,1); y_resb=res_data(:,2);
resb = res_data(:,3);

all_data = load("Data/" + subbasin + "/data_resistivity.csv", 'ascii');
x_all=all_data(:,1); y_all=all_data(:,2);

% Set up the grid
dx=500;
xmin = min(x_all)-2.5*dx;xmax=max(x_all)+2.5*dx;ymin=min(y_all)-2.5*dx; ymax=max(y_all)+2.5*dx;

%xmin = min(x_dataa)-2.5*dx;xmax=max(x_dataa)+2.5*dx;ymin=min(y_dataa)-2.5*dx; ymax=max(y_dataa)+2.5*dx;

xgv=xmin:dx:xmax; ygv=ymin:dx:ymax; 
mx=length(xgv); my=length(ygv); 
[x_grid,y_grid] =meshgrid(xgv,ygv);
m0 = mx*my;
xgv=reshape(x_grid,[m0,1]); ygv=reshape(y_grid,[m0,1]);



%% get parameters above
[index, weights]= get_parameters(x_resa, y_resa, xgv, ygv, dx);



writematrix([index, weights],"Data/" + subbasin + "/bilinear_model_above_"+ radius +".csv")



[index, weights]= get_parameters(x_resb, y_resb, xgv, ygv, dx);

writematrix([index, weights],"Data/" + subbasin + "/bilinear_model_below_"+ radius +".csv")

% %%

xy = unique([x_all, y_all], 'rows');
[index, weights]= get_parameters(xy(:,1), xy(:,2), xgv, ygv, dx);
% [index, weights]= get_parameters(x_all, y_all, xgv, ygv, dx);
writematrix([index, weights],"Data/" + subbasin + "/bilinear_model_all_"+ radius +".csv")

writematrix([min(x_all) max(x_all) min(y_all) max(y_all)], "Data/" + subbasin + "/xybounds.csv")
%writematrix([min(x_dataa) max(x_dataa) min(y_dataa) max(y_dataa)], "Data/" + subbasin + "/xybounds.csv")
%% get parameters below
% [index, weights, res_data, data, inv_dist, index_dist]= get_parameters(xi_resb, yi_resb, i_resb, xi_datab, yi_datab, i_FCDb, xgv, ygv, dx);
% 
% writematrix([index, weights],"Data/bilinear_model_below.csv")
% save("Data/invdist_below.mat", "inv_dist", "index_dist")
% writematrix(res_data, "Data/res_data_proc_below.csv")
% writematrix(data, "Data/well_data_proc_below.csv")
% 
%%



function [index, weights]= get_parameters(xi_res, yi_res, xgv, ygv, dx)

%% Get Inverse Distance Parameters
index = NaN(length(xi_res),4);
weights = NaN(length(xi_res),4);
it=1;
for i = 1:length(xi_res)
    x=xi_res(i); y =yi_res(i); 
    xindex=find(abs(xgv-x)<=dx);
    yindex = find(abs(ygv-y)<=dx);
    ind=intersect(xindex, yindex);
    xvals=xgv(ind); yvals=ygv(ind);
    x1=xvals(1); x2=xvals(3); y1=yvals(1); y2=yvals(2);
    w1=(x2-x)*(y2-y)/((x2-x1)*(y2-y1));
    w2=(x2-x)*(y-y1)/((x2-x1)*(y2-y1));
    w3=(x-x1)*(y2-y)/((x2-x1)*(y2-y1));
    w4=(x-x1)*(y-y1)/((x2-x1)*(y2-y1));
    weights_temp = [w1 w2 w3 w4];
    weights(it,:)=weights_temp;
    index(it,:)=ind;
    it = it+1;
end

end

function [index, weights]= get_parameters_res(xi_res, yi_res, xgv, ygv, dx)

%% Get Inverse Distance Parameters
index = NaN(length(xi_res),4);
weights = NaN(length(xi_res),4);
it=1;
for i = 1:length(xi_res)
    x=xi_res(i); y =yi_res(i); 
    xindex=find(abs(xgv-x)<=dx);
    yindex = find(abs(ygv-y)<=dx);
    ind=intersect(xindex, yindex);
    if length(ind)<4
       xvals=xgv(ind); yvals=ygv(ind);
       %ind = [ind', ind'];
       weights(it,:)=[0.25, 0.25, 0.25, 0.25];
       index(it,:)=[ind, ind, ind, ind];
    end
    if isempty(ind)
        xindex=find(abs(xgv-x)==min(abs(xgv-x)));
        yindex = find(abs(ygv-y)==min(abs(ygv-y)));
        ind=intersect(xindex, yindex);
        weights(it,:)=[0.25, 0.25, 0.25, 0.25];
        index(it,:)=[ind, ind, ind, ind];
        it = it+1;
    end
    if length(ind)==4
        xvals=xgv(ind); yvals=ygv(ind);
        x1=xvals(1); x2=xvals(3); y1=yvals(1); y2=yvals(2);
        w1=(x2-x)*(y2-y)/((x2-x1)*(y2-y1));
        w2=(x2-x)*(y-y1)/((x2-x1)*(y2-y1));
        w3=(x-x1)*(y2-y)/((x2-x1)*(y2-y1));
        w4=(x-x1)*(y-y1)/((x2-x1)*(y2-y1));
        weights_temp = [w1 w2 w3 w4];
        weights(it,:)=weights_temp;
        index(it,:)=ind;
        it = it+1;
    end
end

end