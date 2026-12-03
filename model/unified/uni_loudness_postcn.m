function N0 = uni_loudness_postcn(env, Lgrid, pt, cfs, dz, P, tauL, p)
%UNI_LOUDNESS_POSTCN  Separate long-term loudness read-out, integrated after NEA (CN stage).
%   Short-term NEA-pooled loudness N(t) (loudness channel tau0, w0) is passed
%   through a first-order leaky integrator in the N^p domain,
%   NL(t) = (LP_tauL(N(t)^p))^(1/p), and the peak of NL is returned.
%   p = 1 integrates loudness; larger p integrates a less compressed quantity.
%   The CLS read-out (mean of N(t)) is not changed.
Q = P; Q.mod_cfs = []; fs = 4000;
a = exp(-1 / (tauL * fs));
N0 = zeros(size(Lgrid));
for il = 1:numel(Lgrid)
    R = uni_frontend(uni_rate(env, Lgrid(il), pt, Q), fs, cfs, Q);
    Nsum = dz * R.Ns;
    W = max(Nsum ./ max(R.Mx, 1e-12), 1);
    Nt = Nsum .* W .^ (-P.w0);
    NL = filter(1 - a, [1, -a], max(Nt, 0) .^ p) .^ (1 / p);
    N0(il) = max(NL);
end
end
