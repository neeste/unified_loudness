function [th, dps] = uni_thr_grid(make_sig, make_ref, xg, V, win_s, ntok, sig0, sigm, variant, Sref)
%UNI_THR_GRID  Threshold on an ascending parameter grid xg (d' = 1), paired tokens.
%   make_sig(tok, x) and make_ref(tok) return 32-kHz waveforms scaled so that
%   level 0 dB re unit RMS corresponds to the carrier at V.Lspl dB SPL.
%   Returns the threshold and d' at each grid value for the given variant.
if nargin < 10 || isempty(Sref)
    Sref = uni_am_stats(make_ref, V.Lspl, ntok, V.pt, V.cfs, V.dz, V.P, win_s);
end
dps = zeros(size(xg));
for j = 1:numel(xg)
    S = uni_am_stats(@(tok) make_sig(tok, xg(j)), V.Lspl, ntok, V.pt, V.cfs, V.dz, V.P, win_s);
    dps(j) = uni_dprime_stats(S, Sref, sig0, sigm, 'detect', variant);
    if dps(j) >= 1.5, dps(j+1:end) = Inf; break; end
end
th = threshold_m(dps, xg);
end
