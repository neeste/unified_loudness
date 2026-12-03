function Nt = local_nt(x, Ls, V, P)
%LOCAL_NT  NEA-pooled short-term loudness N(t) (4 kHz) of waveform x at Ls dB (loudness channel only).
x = x(1:8*floor(numel(x)/8)); e = uni_fb(x, []);
R = uni_frontend(uni_rate(e, Ls, V.pt, P), 4000, V.cfs, P);
Ns = V.dz * R.Ns; W = max(Ns ./ max(R.Mx, 1e-12), 1); Nt = max(Ns .* W .^ (-P.w0), 0);
end
