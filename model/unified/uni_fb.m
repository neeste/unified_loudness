function [env, FB] = uni_fb(x, FB)
%UNI_FB  60-channel gammatone envelope of an arbitrary 32-kHz signal.
%   [env, FB] = uni_fb(x) returns 60 x (numel(x)/8) envelopes at 4 kHz,
%   using the same filters, normalization and |y|/sqrt(2) block averaging
%   as ul_build_gammatone_envelopes (SuppPub3.py). numel(x) must be a
%   multiple of 8. Pass FB back in to reuse the filter spectra.
FS = 32000; N = numel(x);
if nargin < 2 || isempty(FB) || FB.N ~= N
    N_CH = 60;
    z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), N_CH);
    cfs = ul_erbrate2hz(z); erbs = 24.7 * (4.37 * cfs / 1000 + 1);
    IR = round(0.10 * FS); t = (0:IR-1) / FS;
    H = complex(zeros(N_CH, IR));
    for k = 1:N_CH
        h = t.^3 .* exp(-2*pi*1.019*erbs(k)*t) .* exp(1i*2*pi*cfs(k)*t);
        H(k, :) = h * (2 / abs(sum(h .* exp(-1i*2*pi*cfs(k)*t))));
    end
    FB.N = N; FB.NFFT = 2^ceil(log2(N + IR - 1));
    FB.H = fft(H, FB.NFFT, 2); FB.cfs = cfs; FB.dz = z(2) - z(1);
end
Y = ifft(bsxfun(@times, FB.H, fft(x(:).', FB.NFFT)), [], 2);
e = abs(Y(:, 1:N)) / sqrt(2);
env = squeeze(mean(reshape(e.', 8, N/8, 60), 1)).';
end
