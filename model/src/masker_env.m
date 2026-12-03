function a = masker_env(fc, n, fs, rms_depth, seed)
%MASKER_ENV  Envelope 1 + Gaussian noise band (half octave around fc), given RMS depth.
%   fc = 0 returns a flat envelope (no masker). The result is clipped at 0.
if fc == 0, a = ones(1, n); return; end
ul_rng_state(seed);
X = fft(randn(1, n)); f = (0:n-1) * fs / n; f(f > fs/2) = f(f > fs/2) - fs; af = abs(f);
X(af < fc * 2^-0.25 | af > fc * 2^0.25) = 0;
x = real(ifft(X)); x = x / std(x) * rms_depth;
a = max(1 + x, 0);
end
