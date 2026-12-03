function N0 = uni_loudness_peak(env, Lgrid, pt, cfs, dz, P, how, win)
%UNI_LOUDNESS_PEAK  Pooled loudness of one stimulus at each level of Lgrid.
%   env : 60 x T gammatone envelope at 0 dB (from uni_fb), 4 kHz
%   how : 'max' (peak) or 'mean' of NEA-pooled short-term loudness
%   win : logical 1 x T read-out window (default: whole buffer)
%   Uses P.tau_pre (integration before Eq. 1), P.tau0 (loudness channel)
%   and P.w0 (NEA weight).
if nargin < 7 || isempty(how), how = 'max'; end
if nargin < 8, win = []; end
Q = P; Q.mod_cfs = [];
N0 = zeros(size(Lgrid));
for il = 1:numel(Lgrid)
    R = uni_frontend(uni_rate(env, Lgrid(il), pt, Q), 4000, cfs, Q);
    N0(il) = uni_pool_loudness(R.Ns, R.Mx, dz, P.w0, how, win);
end
end
