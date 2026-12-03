function peri = ul_build_gammatone_envelopes(freqs, leib_bw, opts)
%UL_BUILD_GAMMATONE_ENVELOPES  60-channel 4th-order complex gammatone envelopes.
%   peri = ul_build_gammatone_envelopes(freqs, leib_bw, opts)
%   Port of build_gammatone_envelopes() in SuppPub3.py: 32-kHz, 0.5-s
%   stimuli at 0 dB re unit RMS, 100-ms raised-cosine ramps, envelope
%   |y|/sqrt(2) block-averaged by 8 to 4 kHz and rounded to single
%   precision (as the Python cache stores float32).
%
%   opts.phases : struct from ul_load_noise_phases (NumPy random phases),
%                 or [] to draw phases with the MATLAB/Octave generator.
%   opts.er3a   : true to also compute the ER-3A variants (6-kHz analysis only).
%   Envelope arrays are (stimulus, channel, time) or (freq, token, channel, time).

if nargin < 3, opts = struct(); end
if ~isfield(opts, 'phases'), opts.phases = []; end
if ~isfield(opts, 'er3a'), opts.er3a = false; end
if ~isfield(opts, 'verbose'), opts.verbose = true; end

FS = 32000; DUR = 0.5; RAMP_MS = 100;
N_SAMP = round(FS * DUR);
t = (0:N_SAMP-1) / FS;
ENV_DS = 8; FS_ENV = FS / ENV_DS; N_ENV = N_SAMP / ENV_DS;

nr = round(RAMP_MS * 1e-3 * FS);
WIN = ones(1, N_SAMP);
r = 0.5 * (1 - cos(pi * (0:nr-1) / nr));
WIN(1:nr) = r; WIN(end-nr+1:end) = fliplr(r);

N_CH = 60;
z_ch = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), N_CH);
dz = z_ch(2) - z_ch(1);
cfs = ul_erbrate2hz(z_ch);
erbs = 24.7 * (4.37 * cfs / 1000 + 1);

IR_LEN = round(0.10 * FS);
t_ir = (0:IR_LEN-1) / FS;
H = complex(zeros(N_CH, IR_LEN));
for k = 1:N_CH
    b_k = 1.019 * erbs(k);
    h = (t_ir .^ 3) .* exp(-2*pi*b_k*t_ir) .* exp(1i*2*pi*cfs(k)*t_ir);
    g_pos = sum(h .* exp(-1i*2*pi*cfs(k)*t_ir));
    H(k, :) = h * (2 / abs(g_pos));
end
N_FFT = 2 ^ ceil(log2(N_SAMP + IR_LEN - 1));
H_FFT = fft(H, N_FFT, 2);

    function env = run_fb(x)
        X = fft(x, N_FFT);
        Y = ifft(bsxfun(@times, H_FFT, X), [], 2);
        Y = Y(:, 1:N_SAMP);
        e = abs(Y) / sqrt(2);
        e = reshape(e.', ENV_DS, N_ENV, N_CH);          % (8, N_ENV, ch)
        env = double(single(squeeze(mean(e, 1)).'));    % (ch, N_ENV)
    end

    function x = norm_win(x)
        x = x / sqrt(mean(x .^ 2)) .* WIN;
    end

    function x = gen_tone(fc)
        x = norm_win(cos(2*pi*fc*t));
    end

    function x = gen_sam(fc, fm)
        x = norm_win((1 + sin(2*pi*fm*t)) .* cos(2*pi*fc*t));
    end

    function x = gen_flat_noise(fc, bw_oct, ph)
        fL = fc * 2^(-bw_oct/2); fH = fc * 2^(bw_oct/2);
        nb = N_SAMP/2 + 1;
        ff = (0:nb-1) * FS / N_SAMP;
        mask = (ff >= fL) & (ff <= fH);
        if isempty(ph), ph = 2*pi*rand(1, sum(mask)); end
        if numel(ph) ~= sum(mask)
            error('ul:phase', 'Phase vector length %d does not match %d bins', numel(ph), sum(mask));
        end
        spec = complex(zeros(1, nb));
        spec(mask) = exp(1i * ph(:).');
        x = ul_irfft(spec, N_SAMP);
        x = norm_win(x);
    end

    function x = gen_5tc(fc, bw_hz)
        fmax = 0.5 * (bw_hz + sqrt(bw_hz^2 + 4*fc^2));
        fmin = fc^2 / fmax;
        fr = exp(linspace(log(fmin), log(fmax), 5));   % np.geomspace
        x = sum(sin(2*pi*fr(:)*t), 1);
        x = norm_win(x);
    end

% ER-3A curves (supplementary 6-kHz analysis only)
ER3A_F = [250 500 750 1000 1500 2000 3000 4000 6000 8000];
ER3A_CORR_SPEC = [2.7 1.9 1.8 0.2 -1.0 -0.7 0.1 3.9 20.4 29.6];
ER3A_CORR_UW = [2.7-4.5, 1.9-3, 1.8-1.5, 0.2-2, -1.0-0.5, -0.7, 0.1, 3.9-1.5, 20.4-2, 29.6+4];
    function y = apply_er3a(x, fc, curve)
        X = fft(x); X = X(1:N_SAMP/2+1);
        ff = (0:N_SAMP/2) * FS / N_SAMP;
        cfc = ul_np_interp(log2(fc), log2(ER3A_F), curve);
        cf = ul_np_interp(log2(min(max(ff, ER3A_F(1)), ER3A_F(end))), log2(ER3A_F), curve);
        g = 10 .^ ((cfc - cf) / 20); g(1) = 0;
        y = ul_irfft(X .* g, N_SAMP);
    end

nF = numel(freqs); N_TOK = 10;
peri.env_tone = zeros(nF, N_CH, N_ENV);
peri.env_sam_qoct = zeros(nF, N_CH, N_ENV);
peri.env_sam_1oct = zeros(nF, N_CH, N_ENV);
peri.env_sam_20 = zeros(nF, N_CH, N_ENV);
peri.env_sam_100 = zeros(nF, N_CH, N_ENV);
peri.env_noise_qoct = zeros(nF, N_TOK, N_CH, N_ENV);
peri.env_noise_1oct = zeros(nF, N_TOK, N_CH, N_ENV);
if opts.er3a
    peri.env_sam_1oct_er3a = zeros(nF, N_CH, N_ENV);
    peri.env_noise_1oct_er3a = zeros(nF, N_TOK, N_CH, N_ENV);
end

t0 = tic;
for j = 1:nF
    fc = freqs(j);
    jp = j - 1;   % Python index, used in the NumPy seeds 1000*j+tok and 2000*j+tok
    peri.env_tone(j, :, :) = run_fb(gen_tone(fc));
    fm_q = fc * (2^0.25 - 1) / (2^0.25 + 1);
    fm_1 = fc / 3;
    x_s1 = gen_sam(fc, fm_1);
    peri.env_sam_qoct(j, :, :) = run_fb(gen_sam(fc, fm_q));
    peri.env_sam_1oct(j, :, :) = run_fb(x_s1);
    peri.env_sam_20(j, :, :) = run_fb(gen_sam(fc, 20));
    peri.env_sam_100(j, :, :) = run_fb(gen_sam(fc, 100));
    if opts.er3a, peri.env_sam_1oct_er3a(j, :, :) = run_fb(apply_er3a(x_s1, fc, ER3A_CORR_UW)); end
    for tok = 1:N_TOK
        phq = get_phase(opts.phases, 'q', 1000*jp + tok - 1);
        ph1 = get_phase(opts.phases, 'o', 2000*jp + tok - 1);
        xq = gen_flat_noise(fc, 0.25, phq);
        x1 = gen_flat_noise(fc, 1.00, ph1);
        peri.env_noise_qoct(j, tok, :, :) = reshape(run_fb(xq), [1 1 N_CH N_ENV]);
        peri.env_noise_1oct(j, tok, :, :) = reshape(run_fb(x1), [1 1 N_CH N_ENV]);
        if opts.er3a
            peri.env_noise_1oct_er3a(j, tok, :, :) = reshape(run_fb(apply_er3a(x1, fc, ER3A_CORR_SPEC)), [1 1 N_CH N_ENV]);
        end
    end
    if opts.verbose, fprintf('  filterbank: %5.0f Hz done (%.1f s)\n', fc, toc(t0)); end
end
peri.env_leibold = zeros(numel(leib_bw), N_CH, N_ENV);
for i = 1:numel(leib_bw)
    peri.env_leibold(i, :, :) = run_fb(gen_5tc(1000, leib_bw(i)));
end

peri.fs_env = FS_ENV; peri.cfs = cfs; peri.z_ch = z_ch; peri.dz = dz;
peri.erbs = erbs; peri.freqs = freqs;
peri.phase_source = 'numpy';
if isempty(opts.phases), peri.phase_source = 'native'; end
end

function ph = get_phase(P, band, seed)
% band 'q' = quarter-octave, 'o' = one-octave. Seeds alone are not unique
% keys (1000*2 = 2000*1), and the two bands draw different numbers of phases.
if isempty(P), ph = []; return; end
key = sprintf('%s_s%d', band, seed);
if ~isfield(P, key)
    error('ul:phase', 'No NumPy phase vector stored for seed %d', seed);
end
ph = P.(key);
end
