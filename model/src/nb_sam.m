function y = nb_sam(c, n, tt, fm, m, bw, fs)
%NB_SAM  SAM on a narrowband carrier with equal power; the 314-Hz case is
%   re-filtered to the carrier band after modulation (as in Dau et al. 1997a).
y = c;
y(1:n) = c(1:n) .* (1 + m * sin(2*pi*fm*tt));
if bw > 100
    N = numel(y); X = fft(y); f = (0:N-1) * fs / N; f(f > fs/2) = f(f > fs/2) - fs;
    X(abs(abs(f) - 5000) > bw/2) = 0; y = real(ifft(X));
end
y = y * sqrt(sum(c .^ 2) / sum(y .^ 2));
end
