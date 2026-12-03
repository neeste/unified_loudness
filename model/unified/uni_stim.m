function x = uni_stim(kind, fs, dur, pad, varargin)
%UNI_STIM  Test stimuli at 0 dB re unit RMS (steady-state part), 32 kHz.
%   x = uni_stim('tone', fs, dur, pad, fc, ramp_s)
%   x = uni_stim('noise', fs, dur, pad, f_lo, f_hi, ramp_s, seed)  flat-spectrum, random phase
%   x = uni_stim('sam', fs, dur, pad, carrier_x, fm, m, ramp_s)     SAM on a given carrier
%   dur : stimulus duration including ramps (s); pad : silence after (s)
%   SAM is scaled to equal RMS with the unmodulated carrier (level-compensated).
n = round(dur * fs); t = (0:n-1) / fs;
switch kind
    case 'tone'
        fc = varargin{1}; ramp = varargin{2};
        y = sqrt(2) * sin(2*pi*fc*t);
    case 'noise'
        flo = varargin{1}; fhi = varargin{2}; ramp = varargin{3}; seed = varargin{4};
        ul_rng_state(seed);
        nb = floor(n/2) + 1; ff = (0:nb-1) * fs / n;
        sp = complex(zeros(1, nb)); msk = ff >= flo & ff <= fhi;
        sp(msk) = exp(1i * 2*pi * rand(1, sum(msk)));
        if mod(n, 2), full = [sp, conj(sp(end:-1:2))]; else, full = [sp, conj(sp(end-1:-1:2))]; end
        y = real(ifft(full)); y = y / sqrt(mean(y.^2));
    case 'sam'
        c = varargin{1}; fm = varargin{2}; m = varargin{3}; ramp = varargin{4};
        y = c(1:n) .* (1 + m * sin(2*pi*fm*t));
        y = y / sqrt(1 + m^2/2);
    otherwise, error('uni:stim', 'unknown stimulus %s', kind);
end
nr = round(ramp * fs);
if nr > 0
    w = 0.5 * (1 - cos(pi * (0:nr-1) / nr));
    y(1:nr) = y(1:nr) .* w; y(end-nr+1:end) = y(end-nr+1:end) .* fliplr(w);
end
x = [y, zeros(1, round(pad * fs))];
x = [x, zeros(1, mod(-numel(x), 8))];
end
