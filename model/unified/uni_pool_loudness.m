function N0 = uni_pool_loudness(Ns, Mx, dz, w0, how, win)
%UNI_POOL_LOUDNESS  Stage 5 for the loudness channel: NEA (Eq. 2) at every
%   time sample, then the peak ('max') or mean over the analysis window.
%   Ns, Mx : (... x T) across-CF sum and max of the lowpassed rate
%   N0(t) = (dz*Ns)^(1-w0) * Mx^w0 when dz*Ns >= Mx (W >= 1), else dz*Ns.
if nargin < 6 || isempty(win), win = true(1, size(Ns, ndims(Ns))); end
Nsum = dz * Ns;
W = max(Nsum ./ max(Mx, 1e-12), 1);
Nt = Nsum .* W .^ (-w0);
d = ndims(Nt);
idx = repmat({':'}, 1, d); idx{d} = win;
Nt = Nt(idx{:});
switch how
    case 'max', N0 = max(Nt, [], d);
    case 'mean', N0 = mean(Nt, d);
    otherwise, error('uni:pool', 'unknown read-out %s', how);
end
end
