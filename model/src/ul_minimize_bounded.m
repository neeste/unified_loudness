function [x, f, info] = ul_minimize_bounded(fun, x0, bounds, opts)
%UL_MINIMIZE_BOUNDED  Bound-constrained quasi-Newton minimizer (L-BFGS-B stand-in).
%   [x, f, info] = ul_minimize_bounded(fun, x0, bounds, opts)
%   Projected BFGS with forward-difference gradients, written to behave like
%   scipy.optimize.minimize(method='L-BFGS-B') with default settings, so the
%   port needs no toolbox:
%     finite-difference step 1e-8 (absolute), ftol = 2.22e-9 (factr 1e7),
%     pgtol = 1e-5, maxiter = 15000.
%   It is not a line-by-line port of L-BFGS-B, so it can stop at a slightly
%   different point on flat objectives.
%   bounds is k x 2 [lower upper]. opts.maxiter overrides the iteration cap.
%   If opts.use_fmincon is true and fmincon exists, fmincon (SQP) is used instead.
if nargin < 4, opts = struct(); end
if ~isfield(opts, 'maxiter'), opts.maxiter = 15000; end
if ~isfield(opts, 'ftol'), opts.ftol = 2.220446049250313e-09; end
if ~isfield(opts, 'pgtol'), opts.pgtol = 1e-5; end
if ~isfield(opts, 'eps'), opts.eps = 1e-8; end
if ~isfield(opts, 'use_fmincon'), opts.use_fmincon = false; end
lb = bounds(:, 1).'; ub = bounds(:, 2).';
x = min(max(x0(:).', lb), ub);
n = numel(x);
info.nfev = 0;

if opts.use_fmincon && exist('fmincon', 'file') == 2
    o = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', ...
        'FiniteDifferenceStepSize', 1e-8, 'OptimalityTolerance', 1e-8, 'StepTolerance', 1e-12);
    [x, f, ~, out] = fmincon(@(z) fun(z), x, [], [], [], [], lb, ub, [], o);
    info.nfev = out.funcCount; info.method = 'fmincon-sqp';
    return;
end
info.method = 'projected-bfgs';

f = fun(x); info.nfev = 1;
g = grad(x, f);
Hinv = eye(n);
for it = 1:opts.maxiter
    pg = proj_grad(x, g);
    if max(abs(pg)) <= opts.pgtol, break; end
    free = ~((x <= lb & g > 0) | (x >= ub & g < 0));
    d = zeros(1, n);
    d(free) = -(Hinv(free, free) * g(free).').';
    if g * d.' >= 0                       % not a descent direction: reset
        Hinv = eye(n);
        d = zeros(1, n); d(free) = -g(free);
    end
    % Projected backtracking line search (Armijo)
    t = 1; accepted = false;
    for ls = 1:40
        xn = min(max(x + t * d, lb), ub);
        fn = fun(xn); info.nfev = info.nfev + 1;
        if fn <= f + 1e-4 * (g * (xn - x).')
            accepted = true; break;
        end
        t = t * 0.5;
    end
    if ~accepted, break; end
    gn = grad(xn, fn);
    s = xn - x; y = gn - g;
    fold = f;
    x = xn; f = fn; g = gn;
    if (fold - f) / max([abs(fold), abs(f), 1]) <= opts.ftol, break; end
    sy = s * y.';
    if sy > 1e-12 * norm(s) * norm(y)
        rho = 1 / sy;
        V = eye(n) - rho * (s.' * y);
        Hinv = V * Hinv * V.' + rho * (s.' * s);
    end
end
info.niter = it;

    function gr = grad(xc, fc)
        gr = zeros(1, n);
        for i = 1:n
            h = opts.eps;
            xi = xc;
            if xc(i) + h > ub(i), h = -h; end   % step inward at the upper bound
            xi(i) = xc(i) + h;
            gr(i) = (fun(xi) - fc) / h;
        end
        info.nfev = info.nfev + n;
    end
    function pg = proj_grad(xc, gr)
        pg = gr;
        pg(xc <= lb & gr > 0) = 0;
        pg(xc >= ub & gr < 0) = 0;
    end
end
