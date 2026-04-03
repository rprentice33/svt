function [s_hat,sig2,LAMBDA,MU] = LinPCGA(y,h,R,X,V,D,s0,hs0)
%  function [s_hat,sig2,LAMBDA,MU] = LinPCGA(y,h,R,X,V,D,s0,hs0)
%  
%       Linear Principal Component Geostatistical Approach
%       Calculates best estimates and covariance matrix of an
%       unknown vector using linear inverse problem
%       also computes LAMBDA and MU
%       The function is called ith 6 or 8 arguments
%       The function also displays some diagnostics:
%         Q2 should be close to 1
%         cR should be as small as reasonably possible
%         Eff condition number should be small
%
%  y - vector of measurements, n by 1
%  h - function handle for observation black box, y = h(s)
%        it takes one input and has one output
%      if problem is linearized, the second argument is
%        the MVP version of the forward map 
%  R - Covariance matrix for measurement residual, n by n
%        if R is scalar, R = R*eye(n)
%  X - Drift matrix for s, m by p, must have rank >0
%  V,D - Matrices m by k and k by k, respectively, 
%        such that Q = V*D*V', V'*X = 0;
%  s0,hs0 - If called with eight arguments, it is understood 
%           that the problem is linearized about s0, with 
%           hs0
%   
%
%  s_hat - Best estimates (posterior mean) for unknowns
%  sig2 - MSE (diagonal of posterior covariance matrix) 
%
%   PKK, May 2023


n = size(y,1);
p = size(X,2);
[m,K] = size(V);

if isscalar(R)
    R = R*eye(n);
end
X = orth(X); %orthogonalize

PHI = zeros(n,p);
for k = 1:p
    PHI(:,k) = h(X(:,k));
end

A = zeros(n,K);
for k = 1:K
    A(:,k) = h(V(:,k));
end

AD = A*D; 
PSI = AD*A' + R; PSI = (PSI+PSI')/2;
ADVT = AD*V';

AA = [PSI, PHI; PHI', zeros(p)]; 
bb = [ADVT; X'];

SOL = AA\bb; 
LAMBDA = (SOL(1:n,:))'; 
MU = SOL(n+1:n+p,:);

if nargin ==6
    s_hat = LAMBDA*y;
elseif nargin==8;
    %s_hat = s0 + LAMBDA*(y-hs0);
    s_hat = LAMBDA*(y-hs0+h(s0));
else
    error('use 6 or 8 input arguments')
end

sig2 = zeros(m,1);
for k = 1:m
   Bk = LAMBDA(k,:)*A - V(k,:);
   sig2(k) = Bk*D*Bk' + LAMBDA(k,:)*R*LAMBDA(k,:)';
end

%% Diagnostics
disp('FAST DIAGNOSTIC CHECKING')
P = null(PHI')'; PSIz = P*PSI*P';
effcond = cond(PSIz);

if nargin == 6
    z = P*y;
elseif nargin == 8
    z = P*(y-hs0+h(s0));
end

T = orth(PSIz)'; 
V = T*PSIz*T'; V = (V+V')/2;
deltavar = diag(V);
if min(deltavar) <= 0
    error('Model cov matrix of res is not positive definite')
end
deltares = T*z;
epsres = deltares./sqrt(deltavar);
N = n-p;
Q2 = sum(epsres.^2)/N;
cR = Q2*exp(sum(log(deltavar))/N);

disp(['Q2 statistic is ',num2str(Q2)])
disp(['cR statistic is ',num2str(cR)])
disp(['Eff. cond. number is ', num2str(effcond)])

end