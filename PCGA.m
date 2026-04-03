function s1 = PCGA(y,h,alpha,R,X,V,D,s0,Dsmax,critJ)
%  function s1 = PCGA(y,h,alpha,R,X,V,D,s0,Dsmax,critJ)
%
%       Principal Component Geostatistical Approach
%       Calculates best estimates
%       Applies iterative Gauss-Newton method with
%          trust region using latent variables
%       The function is called with 10 arguments
%
%  y - vector of measurements, n by 1
%  h - function handle for forward-map black box,
%        y = h(s), has one input and has one output
%  alpha - parameter used to construct the MVP function
%        1.E-8 or greater
%  R - Covariance matrix for measurement residual, n by n
%        if R is scalar, R = R*eye(n)
%  X - Drift matrix for s, m by p, must have rank p>0
%        should be X'*X = I
%  V,D - Matrices m by k and k by k, respectively,
%        such that Q = V*D*V', V'*X = 0;
%  s0 - Starting value
%  Dsmax - length of maximum allowed change in s
%  critJ - criterion of convergence, should depend on m
%
%
%  s1 - Best estimates (posterior mean) for unknowns
%
%  PKK, May 2023

%%
n = size(y,1);
p = size(X,2);
[m,K] = size(V);

if isscalar(R)
    R = R*eye(n);
end

g = [zeros(p,1);(diag(D)).^(-1)];
U = [X,V]; N = p+K;

%% Initialize
% Note: J is obj function value
%   M is obj function value of model problem
hs0 = h(s0);
x0 = U'*s0;
J0 = OBJFUN(x0,U,g,R,y,hs0)
hMVP = @(s) (h(s0+alpha*s)-hs0)/alpha;
DJ = -1/eps; DM = -1/eps;
M0 = 0;
iter = 0;

%% Iterations
%
while ((-DM>critJ)&(iter<100))
    iter = iter+1;
    disp(['iteration: ',num2str(iter)])
    % formulation:
    A = zeros(n,N);
    for k = 1:N
        A(:,k) = hMVP(U(:,k));
    end

    grad = g'*x0 - A'*(R\(y-hs0));
    B = diag(g) + A'*(R\A);

    %stepB is full step
    stepB = -B\grad;

    if norm(stepB) <= Dsmax
        step = stepB; active = false;
    else
        %stepSD is full steepest descend step
        stepSD = -(Dsmax/norm(grad))*grad;
        %stepU is "minimizer" along steepest descent step
        stepU = -(norm(grad)^2/(grad'*B*grad))*grad;
        if norm(stepSD) <= norm(stepU)
            step = stepSD; active = true;
        else
            fun = @(tau) norm(stepU+(tau-1)*(stepB-stepU)) - Dsmax;
            tau = fzero(fun,[1,2]);
            step = stepU+(tau-1)*(stepB-stepU);
            active = true;
        end
    end

    x1 = x0 + step;
    hs1 = h(U*x1); J1 = OBJFUN(x1,U,g,R,y,hs1);
    M1 = grad'*step + 0.5*step'*(B*step);

    DJ = J1 - J0
    % model improvement
    DM = M1;
    % performance ratio
    rho = DJ/DM
    % update Dsmax
    if rho < 0.25
        Dsmax = Dsmax/4;
    elseif rho>0.75 & active
        Dsmax = 2*Dsmax;
    end
    % check for progress
    if rho>0.125
        x0 = x1; s0 = U*x0;
        hs0 = hs1;
        J0 = J1;
        hMVP = @(s) (h(s0+alpha*s)-hs0)/alpha;
    else
        if DM>0
            warning('Linearized problem failure')
        end
    end

end
s1 = U*x1;

end

function J = OBJFUN(x,U,g,R,y,hs)
b = x'*(x.*g);
dis = y-hs;
J = b + dis'*(R\dis); J = J/2;
end
