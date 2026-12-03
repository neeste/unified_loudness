function [x, f, info] = ul_differential_evolution(fun, bounds, opts)
%UL_DIFFERENTIAL_EVOLUTION  Global minimizer modelled on scipy.optimize.differential_evolution.
%   Strategy 'best1bin', Latin-hypercube initialization, population
%   popsize*k, mutation dithered in [0.5, 1) once per generation,
%   recombination 0.7, immediate updating, convergence when
%   std(energies) <= atol + tol*|mean(energies)|, then a bounded
%   quasi-Newton polish (ul_minimize_bounded). SuppPub3.py calls it with
%   seed=42, maxiter=40, popsize=6, tol=1.5e-3, polish=True.
%   The random stream differs from NumPy's, so fitted values can differ in
%   the last digits on flat objectives.
if nargin < 3, opts = struct(); end
def = struct('maxiter', 40, 'popsize', 6, 'tol', 1.5e-3, 'atol', 0, 'mutation', [0.5 1], ...
             'recombination', 0.7, 'seed', 42, 'polish', true);
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = def.(fn{i}); end, end

lb = bounds(:, 1).'; ub = bounds(:, 2).';
k = numel(lb);
np = opts.popsize * k;
rs = ul_rng_state(opts.seed);
info.nfev = 0;

% Latin hypercube in [0,1)
seg = 1 / np;
U = zeros(np, k);
for j = 1:k
    smp = seg * rand(np, 1) + (0:np-1).' * seg;
    U(:, j) = smp(randperm(np));
end
E = zeros(np, 1);
for i = 1:np, E(i) = fun(scale(U(i, :))); end
info.nfev = info.nfev + np;
[~, ib] = min(E);
U([1 ib], :) = U([ib 1], :); E([1 ib]) = E([ib 1]);

for gen = 1:opts.maxiter
    F = opts.mutation(1) + rand * (opts.mutation(2) - opts.mutation(1));
    for i = 1:np
        cand = setdiff(1:np, i);
        cand = cand(randperm(numel(cand)));
        r1 = cand(1); r2 = cand(2);
        bprime = U(1, :) + F * (U(r1, :) - U(r2, :));
        trial = U(i, :);
        fill = randi(k);
        cr = rand(1, k) < opts.recombination;
        cr(fill) = true;
        trial(cr) = bprime(cr);
        bad = trial < 0 | trial > 1;               % scipy: re-draw out-of-range genes
        trial(bad) = rand(1, sum(bad));
        et = fun(scale(trial)); info.nfev = info.nfev + 1;
        if et <= E(i)
            U(i, :) = trial; E(i) = et;
            if et <= E(1)
                U([1 i], :) = U([i 1], :); E([1 i]) = E([i 1]);
            end
        end
    end
    if std(E, 1) <= opts.atol + opts.tol * abs(mean(E)), break; end
end
info.nit = gen;
x = scale(U(1, :)); f = E(1);
if opts.polish
    [xp, fp, pinfo] = ul_minimize_bounded(fun, x, bounds);
    info.nfev = info.nfev + pinfo.nfev;
    if fp < f, x = xp; f = fp; end
end
ul_rng_state(rs);

    function z = scale(u)
        z = lb + u .* (ub - lb);
    end
end
