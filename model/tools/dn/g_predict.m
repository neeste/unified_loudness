function [pr, lb] = g_predict(C, X, q, mode)
%G_PREDICT  Instantaneous (per time sample) across-CF read-outs on the loudness channel, mean over time.
%   'gdn' : Eq. 3 with a global pool (sigma = 1e4 ERB), q = [p, log10 s0]
%   'gnea': activity-gated NEA (JASA EL M1b form, per sample), q = [w0, mu0, sigma_w]:
%           w(t) = w0 exp(-((log10 Nsum(t) - mu0)/sigma_w)^2)
    function N = pool(S)
        sz = size(S); Y = double(reshape(S, [], 60));
        if strcmp(mode, 'gdn')
            Nt = ul_readout_dn_eq2(Y, C.dz, C.Z_DIST, q(1), 1e4, q(2));
        else
            Ns = C.dz * sum(Y, 2); W = max(Ns ./ max(max(Y, [], 2), 1e-12), 1);
            w = q(1) * exp(-((log10(max(Ns, 1e-12)) - q(2)) / q(3)) .^ 2); Nt = Ns .* W .^ (-w);
        end
        N = mean(reshape(Nt, sz(1:4)), 4);
    end
Nt0 = reshape(pool(X.tone), 8, []); pr = struct();
for i = 1:numel(C.ALL_K)
    k = C.ALL_K{i}; N = pool(X.(k)); N = reshape(mean(N, 2), size(N, 1), size(N, 3));
    pr.(k) = ul_ddb_from_N(N, Nt0, C.L_EVAL, C.L_TONE_GRID);
end
g1k = cummax(Nt0(4, :)) + linspace(0, 1e-12, numel(C.L_TONE_GRID));
lb = ul_np_interp(reshape(pool(X.leib), 1, []), g1k, C.L_TONE_GRID) - 60; lb = lb(:).';
end
