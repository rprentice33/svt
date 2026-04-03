 )%laterally and vertically
function generate_FCD1
%% Determine Parameters
subbasin = "Kings";
radius ="200";
s_fine=log(20); % starting res fine value
s_coarse=log(45); %starting res coarse value
theta1 = 10^1; % adjustable parameter
theta2 = 10^-3.5 ; % adjustable parameter
K = 300; % principile components uses

%% Load Data
data = load("Data/" + subbasin + "/well_above_avg_"+radius+".csv",'-ascii');
x_data_a=data(:,1); y_data_a=data(:,2);
FCD_data_a=data(:,3);

%load res data

res_data_a =load("Data/" + subbasin + "/res_above_avg_"+radius+".csv",'-ascii');
R =load("Data/" + subbasin + "/R_above"+radius+".csv",'-ascii');
R = R./max(R);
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
        rho_coarse=exp(s_c);
        %rho_coarse = coarse_min + (coarse_max-coarse_min)/(1+exp(s_c));
        rho_fine=exp(s_f);
        ypred = calc_FCD_at_well(rho_coarse, rho_fine, res_data_a, bilinear_model_above);
    end

s0=ones(m,1); s0(1:m0)=s_coarse; s0(m0+1:2*m0)=s_fine;



lx_t=1; ly_t=1;  lm=1E-8;%determine anistropy
lx =lx_t*ones(m,1);
ly =ly_t*ones(m,1);
%create equivalent separation distance matrix based on anistropy
xv = repmat(xgv,[2,1]); yv = repmat(ygv,[2,1]); 
mv = reshape(repmat(1:2,[m0,1]), [m, 1]);


d = sqrt(((xv(1)-xv(1:m)).^2)./lx.^2 + ((yv(1)-yv(1:m)).^2)./ly.^2+ ...
     +(mv(1)-mv(1:m)).^2/lm^2);
min_d = sqrt((dx^2)./(lx.^2)+(dx^2)./(ly.^2));
gen(1,:) = theta1*g(d, min_d); % generator (first row of Q)
X = zeros(m,4); % drift matrix
X(1:m0,1)= 2*ones(m0,1); X(m0+1:2*m0,2)=ones(m0,1);
X(:,3) = xv/max(xv); X(:,4) = yv/max(yv);
%X(:,5) = mv;
X=orth(X);


[V,D] = eigs(@(a) PR(a,gen,[my, mx, mm],X),m,K);

disp("K")
sum(diag(D)>=max(1.E-5*diag(D)))
%create depth linearly weighted R matrix
r = theta2 * diag(R); % defines R,

alpha = 1.E-8;
srl = 1; critJ = 0.000001*chi2inv(0.001,m);
Dsmax = .0001; % select a reasonable value
%critJ=10^-3;
s0=ones(m,1); s0(1:m0)=s_coarse; s0(m0+1:2*m0)=s_fine;
s_hat = PCGA(FCD_data_a,@(s) h(s),alpha,r,X,V,D,s0,Dsmax,critJ);

hs0 = h(s_hat);
hMVP = @(s) (h(s_hat+alpha*s) - hs0)/alpha;
[s_hat, sig2, LAMBDA,MU] = LinPCGA3D(FCD_data_a,hMVP,r,X,V,D,s_hat,h(s_hat)); 
s_hat(s_hat>150)=150;
y_pred = h(s_hat);
s = reshape(s_hat, [my, mx,mm]);
s_c = reshape(s(:,:,1), [m0,1]);
s_f = reshape(s(:,:,2), [m0,1]);N = length(y_pred);
rho_coarse=exp(s_c);
%rho_coarse = coarse_min + (coarse_max-coarse_min)/(1+exp(-s_c));
rho_fine= exp(s_f);

save("Data/" + subbasin +'/Model/FCD_above_'+radius+'.mat','s_hat')
save("Data/" + subbasin +'/Model/sig2_FCD_above_'+radius+'.mat', 'sig2')
sc_data = rho_coarse; sf_data=rho_fine;

invR = (1./R)';
sumR = sum(invR);
top = dot(((FCD_data_a-y_pred).^2),(invR/sumR));
bot = dot(((FCD_data_a-mean(FCD_data_a)).^2),(invR/sumR));

R2 = 1-top/bot

total = 0;
for i = 1:length(FCD_data_a)
    total = total + abs(FCD_data_a(i)-y_pred(i));
end

avg = total/length(FCD_data_a)
pc=reshape(rho_coarse,[my, mx]);
pf=reshape(rho_fine,[my, mx]);

figure(1)
colormap jet
subplot(131)
hold on
image(xgv, ygv, pc,'CDataMapping','scaled')
scatter(x_data_a, y_data_a)
clim([0,100])
colorbar
hold off

subplot(132)
hold on
image(xgv, ygv, pf,'CDataMapping','scaled')
scatter(x_data_a, y_data_a)
%clim([0,100])
colorbar
hold off
subplot(133)
scatter(x_res_a, y_res_a, [], res_a);
colorbar
clim([15, 50])


figure(2)
hold on 
%histogram(rho_coarse)
histogram(rho_fine)
hold off

figure(6)
subplot(121)
colormap redblue
scatter(x_data_a, y_data_a, 100, y_pred, 'filled')
xlabel("X (meters)")
ylabel("Y (meters)")
clim([0, 1])

subplot(122)
scatter(x_data_a, y_data_a, 100, FCD_data_a, 'filled')
clim([0,1])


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
b = 1./d;
end