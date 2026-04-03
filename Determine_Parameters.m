function Determine_Parameters
subbasin = "Kings";
s_fine=log10(30);
s_coarse=log10(85);


%% Load Data
radius ="80";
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

% Set up the grid
dx=500;
xmin = xybounds(1)-2.5*dx;xmax=xybounds(2)+2.5*dx;ymin=xybounds(3)-2.5*dx; ymax=xybounds(4)+2.5*dx;

%xmin = min(x_data_a)-2.5*dx;xmax=max(x_data_a)+2.5*dx;ymin=min(y_data_a)-2.5*dx; ymax=max(y_data_a)+2.5*dx;

xgv=xmin:dx:xmax; ygv=ymin:dx:ymax; 
mx=length(xgv); my=length(ygv); 
[x_grid,y_grid] =meshgrid(xgv,ygv);
m0 = mx*my;
xgv=reshape(x_grid,[m0,1]); ygv=reshape(y_grid,[m0,1]);
mm=2;  m=mm*mx*my;

% A nested function
    function ypred = h(s)
        s = reshape(s, [my, mx, mm]);
        s_c = reshape(s(:,:,1), [m0,1]);
        s_f = reshape(s(:,:,2), [m0,1]);
        rho_coarse=10.^s_c;
        rho_fine=10.^s_f;
        ypred = calc_FCD_at_well(rho_coarse, rho_fine, res_data_a, bilinear_model_above);
    end




s0=ones(m,1); s0(1:m0)=s_coarse; s0(m0+1:2*m0)=s_fine;

FCD = h(s0);


%% 
lx_t=1; ly_t=1;  lm=1E-3;%determine anistropy
lx =lx_t*ones(m,1);
ly =ly_t*ones(m,1);
%create equivalent separation distance matrix based on anistropy
%xv = cat(1,xgv,xgv,xgv); yv=cat(1,ygv,ygv,ygv); zv=cat(1,zgv,zgv,zgv);
xv = repmat(xgv,[2,1]); yv = repmat(ygv,[2,1]); 
mv = reshape(repmat(1:2,[m0,1]), [m, 1]);


d = sqrt(((xv(1)-xv(1:m)).^2)./lx.^2 + ((yv(1)-yv(1:m)).^2)./ly.^2+ ...
     +(mv(1)-mv(1:m)).^2/lm^2);

min_d = sqrt((dx^2)./(lx.^2)+(dx^2)./(ly.^2));
gen(1,:) = g(d, min_d); % generator (first row of Q)
X = zeros(m,6); % drift matrix
X(1:m0,1)=ones(m0,1); X(m0+1:2*m0,2)=ones(m0,1);
X(1:m0,3) = xgv/max(xv); X(1:m0,4) = ygv/max(yv);
X(m0+1:2*m0,5) = xgv/max(xv); X(m0+1:2*m0,6) = ygv/max(yv);
%X(:,5) = mv;
X=orth(X);

K = 100; % # of principal components 

[V,D] = eigs(@(a) PR(a,gen,[my, mx, mm],X),m,K);

R0=1;
y=FCD_data_a;
crit = 0.0000000001*chi2inv(0.01,m);
maxstep = .1;
th_init = [1 -1];
hs0 = h(s0);
[theta, sig, p] = HLLPCGA(V,D,R0,X,@(s) h(s),y,th_init,crit,maxstep,[],[],[],[])

end

%% SUBFUNCTIONS
function b = PR(a,gen,dims,X)
d = a-X*(X'*a);
c = ToeplitzProduct(d,gen,dims);
b = c-X*(X'*c);
end

function b = g(d, min_d)
index = d<min_d;
d(index)=min_d(index);
b = d.^-1;
end