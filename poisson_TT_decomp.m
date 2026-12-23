function [time,err,TTrank]=poisson_TT_decomp(d,nv,tol, ttrankexact)
tic
%solve Poisson equation using TT decomposition


av=1;
% Number of quadrature points for element computation
nq = nv*2;
% Generate Gauss points and weights
[x1v,w1v] = lgwt(nq, -av, av);

% Legendre polynomials at x1v

[P,d2Pdx] = gegen_dirichlet(x1v, nv);

% Manufactured solution
p    = @(s) sin(pi*s);

if ttrankexact
    uex= @(x) prod(p(x),2);
    ffun = @(x) -d*pi^2*uex(x);

else
    q    = @(x) sum(x.^2,2)/d;
    uex  = @(x) prod(p(x),2) ./ (1 + q(x));
    ffun = @(x) lap_Sg(x, 1./(1+q(x)), ...
         -2*x ./ (d*(1+q(x)).^2), ...
         8*q(x)./(d*(1+q(x)).^3) - 2./(1+q(x)).^2); 
end


% Expand grids to all variables
X = cell(d,1);
for i=1:d
    X{i} = tt_tensor(x1v);
    if (i>1)
        X{i} = tkron(tt_ones(nq, i-1), X{i});
    end
    if (i<d)
        X{i} = tkron(X{i}, tt_ones(nq, d-i));
    end
end

PWd = tt_matrix(repmat({diag(w1v)*P},d,1));


% Truncation tolerance of the operator (coefficients)
tol_op = max(tol*1e-4, 1e-14); 
% It must be much smaller than the solution tolerance to represent the
% operator spectrum well

% Prepare TT tensors of Laplacian
Lap = cell(1,d);
for i=1:d
    G = tt_matrix(d2Pdx);
    if (i>1)
        G = tkron(tt_matrix(repmat({P},i-1,1)), G);
    end
    if (i<d)
        G = tkron(G, tt_matrix(repmat({P},d-i,1)));
    end
    % In the space of quadrature nodes, coefficients are just diag matrices
    Lap{i} = tt_tensor(G);
end
% Parts of the operators were cast to tt_tensors to sum them up efficiently
Lap = amen_sum(Lap, ones(d,1), tol_op, 'kickrank', 4, "verb",0);

% Convert the whole f*grad back to tt_matrix
Lap = tt_matrix(Lap, nq*ones(d,1), nv*ones(d,1));

Lap = PWd'*Lap;


%Right hand function f:

f=approximate_fun(@(x)ffun(x), X, tol_op, "f");

f=PWd'*f;

[u,~,~] = amen_solve2(Lap, f, tol, "local_prec","ljacobi", 'max_full_size', 10, 'nswp', 10, 'trunc_norm', 'resid', 'local_iters', nq, 'resid_damp', 2, "ismex",false, "verb",0, "local_restart",nq);
u=round(u,1e-12);
TTrank = max(round(u,1e-16).r);
time = toc;
basis = @(x) gegen_dirichlet(x, nv);

%% Compare with the exact solution
if d == 2
    t = linspace(-av, av, 101);
    [X1, X2] = meshgrid(t, t);
    Xpts = [X1(:), X2(:)];
    U   = reshape(eval_tt_basis(u, Xpts, basis), size(X1));
    Uex = reshape(uex(Xpts), size(X1));
    E   = abs(U - Uex);
    subplot(1,3,1); imagesc(t, t, U);   axis xy equal tight; colorbar; title('TT solution')
    subplot(1,3,2); imagesc(t, t, Uex); axis xy equal tight; colorbar; title('exact')
    subplot(1,3,3); imagesc(t, t, E);   axis xy equal tight; colorbar; title('error')
   % subplot(1,3,3); iamgesc(t,t,)
    sgtitle(sprintf('polynomials per variable n_v = %d , tol = %.0e', nv, tol));
    E = abs(eval_tt_basis(u, Xpts, basis) - uex(Xpts));
else
    p = sobolset(d);
    Xpts = 2*net(p,1000) - 1;                 % random test points for d > 2
    E = abs(eval_tt_basis(u, Xpts, basis) - uex(Xpts));
end
%fprintf('max |u_TT - u_exact| = %3.3e\n', max(E(:)));
Eexact=abs(uex(Xpts));
[Emax,ind]=max(E);
err=Emax/(Eexact(ind)+1e-10);

%err=max(E,[],"all");

end

% A helper function to safeguard TT-Cross by several runs if necessary
function [F]=approximate_fun(fun, X, tol, fname)
    err_tt = inf;
    iter=0;
    nswp=40;
    kickrank=8;
    while (err_tt>tol*2)
        F = amen_cross(X, fun, tol, 'kickrank', kickrank, "verb",0,"nswp",nswp);
        test_tt = amen_cross(X, fun, tol, 'kickrank', kickrank, "verb",0,"nswp",nswp);
        err_tt = norm(F-test_tt)/norm(F);
        fprintf('TT-Cross error in %s = %3.3e\n', fname, err_tt);
        iter=iter+1;
        if rem(iter,10)==0
            kickrank=kickrank+1;
        end
    end
    F = round(F, tol);
end

function vals = eval_tt_basis(u, Xpts, basis)
    % Evaluate u(x) = sum_j u(j) phi_j1(x1)...phi_jd(xd) at the rows of Xpts
    cores = core2cell(u);
    d = numel(cores);
    M = size(Xpts, 1);
    assert(size(Xpts, 2) == d, 'Xpts must have one column per variable (%d).', d);
    Z = ones(M, 1);
    for k = 1:d
        C = cores{k};
        [r0, nb, r1] = size(C);
        B = basis(Xpts(:, k));
        T = reshape(Z * reshape(C, r0, nb*r1), M, nb, r1);
        Z = reshape(sum(B .* T, 2), M, r1);
    end
    vals = Z;
end


function [B, d2B] = gegen_dirichlet(x, nv)
% GEGEN_DIRICHLET  Fast numeric Gegenbauer basis C_n^(-1/2), n = 2..nv+1.
%   [B, dB, d2B] = gegen_dirichlet(x, nv)
%   B(:,k)   = C_{k+1}^(-1/2)(x)          (vanishes at x = +-1)
%   d2B(:,k) = d2/dx2 C_{k+1}^(-1/2)(x)   = -C_{k-1}^(3/2)'(x)
% Uses C_n^(-1/2) = (P_{n-2} - P_n)/(2n-1) and the Legendre recurrence.

x = x(:);
L = zeros(numel(x), nv+2);     % L(:,j) = P_{j-1}(x), degrees 0..nv+1
L(:,1) = 1;
L(:,2) = x;
for m = 1:nv
    L(:,m+2) = ((2*m+1) * x .* L(:,m+1) - m * L(:,m)) / (m+1);
end

deg = 2:nv+1;                                   % basis degrees
B  = (L(:,deg-1) - L(:,deg+1)) ./ (2*deg - 1);  % (P_{n-2} - P_n)/(2n-1)
%dB = -L(:,deg);                                 % -P_{n-1}

if nargout > 1
    % Legendre derivatives: P'_{m+1} = P'_{m-1} + (2m+1) P_m
    dL = zeros(size(L));                        % dL(:,j) = P'_{j-1}(x)
    dL(:,2) = 1;
    for m = 1:nv
        dL(:,m+2) = dL(:,m) + (2*m+1) * L(:,m+1);
    end
    d2B = -dL(:,deg);                           % -P'_{n-1}
end
end

function f = lap_Sg(x, g, gradg, lapg)
% Laplacian of u = S(x)*g(x), S = prod(sin(pi*x)), x is M-by-d (one point per row)
s = sin(pi*x);  c = cos(pi*x);
[M, d] = size(x);
S  = prod(s, 2);
Lp = cumprod([ones(M,1), s(:,1:end-1)], 2);                   % prod_{j<i} s_j
Rp = fliplr(cumprod([ones(M,1), fliplr(s(:,2:end))], 2));     % prod_{j>i} s_j
dS = pi * c .* Lp .* Rp;                                      % dS/dx_i
f  = -d*pi^2*S.*g + 2*sum(dS.*gradg, 2) + S.*lapg;
end