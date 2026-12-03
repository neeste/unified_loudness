function x = ul_irfft(spec, n)
%UL_IRFFT  Real inverse FFT of a one-sided spectrum (same as numpy.fft.irfft, even n).
%   Imaginary parts of the DC and Nyquist bins are ignored, as in NumPy.
spec = spec(:).';
full = [spec, conj(spec(end-1:-1:2))];
x = real(ifft(full, n));
end
