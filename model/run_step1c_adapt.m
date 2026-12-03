%RUN_STEP1C_ADAPT  Step 1 (duration) for the adaptation variant, both read-outs.
%   Intensity integration before Eq. 1 (tau_pre), loudness channel
%   tau0 = 5 ms, loudness = mean of NEA-pooled short-term loudness over the
%   time the tone is on (onset to offset plus 10 ms for filter delay).
%   w0 for each tau_pre is the step 0b fit. Predictions:
%     (a) threshold shift re 500 ms at constant loudness (500-ms tone at 5 dB SPL);
%     (b) 5-ms minus 200-ms equal-loudness level versus the 200-ms level.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified'));
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
S0 = jsondecode(fileread(fullfile(here, 'results', sprintf('step0c_adapt_tau%03d.json', round(1000*tau_a)))));
if ~exist('tau_a', 'var'), tau_a = 0.050; end
FS = 32000;
z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60); cfs = ul_erbrate2hz(z); dz = z(2) - z(1);
uc = min(max(log10(cfs / 1000), log10(0.25)), log10(4));
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', cfs, uc);
durs = [0.005 0.010 0.020 0.050 0.100 0.200 0.500];
Lg = -20:1:120;
FB = []; env = cell(size(durs)); wins = cell(size(durs));
for id = 1:numel(durs)
    x = uni_stim('tone', FS, durs(id), 0.3, 1000, min(0.0025, durs(id)/2));
    x = [x, zeros(1, round((0.5 - durs(id)) * FS))]; x = x(1:8*floor(numel(x)/8));
    [env{id}, FB] = uni_fb(x, FB);
    t = (0:size(env{id}, 2)-1) / 4000;
    wins{id} = t < durs(id) + 0.010;
end
res = struct('g', {}, 'read', {}, 'w0', {}, 'cls_rmse', {}, 'thr_shift', {}, 'thr_slope', {}, 'Lref', {}, 'loud_int', {});
fprintf('\nStep 1c: temporal integration at 1 kHz with adaptation (tau_a = %.0f ms)\n', 1000*tau_a);
for i = 1:numel(S0)
    c = S0(i);
    P = uni_params('tau0', c.tau0, 'adapt_g', c.g, 'tau_a', tau_a, 'w0', c.w0);
    N = zeros(numel(durs), numel(Lg));
    for id = 1:numel(durs)
        if strcmp(c.read, 'mean'), w = wins{id}; else, w = []; end
        N(id, :) = uni_loudness_peak(env{id}, Lg, pt, cfs, dz, P, c.read, w);
    end
    inv = @(id, n) ul_np_interp(n, cummax(N(id, :)) + linspace(0, 1e-9, numel(Lg)), Lg);
    n_thr = ul_np_interp(5, Lg, N(end, :));
    thr = arrayfun(@(id) inv(id, n_thr), 1:numel(durs)) - 5;
    sl = polyfit(log10(durs(1:4)), thr(1:4), 1);
    Lref = 10:10:90; i200 = find(durs == 0.2);
    li = arrayfun(@(L) inv(1, ul_np_interp(L, Lg, N(i200, :))) - L, Lref);
    res(end+1) = struct('g', c.g, 'read', c.read, 'w0', c.w0, 'cls_rmse', c.rmse, 'thr_shift', thr, 'thr_slope', sl(1), 'Lref', Lref, 'loud_int', li); %#ok<SAGROW>
    fprintf('g %.1f %4s (CLS %.2f dB): threshold slope %6.1f dB/dec | 5 vs 200 ms at 20/40/60 dB: %5.1f %5.1f %5.1f\n', ...
        c.g, c.read, c.rmse, sl(1), li(2), li(4), li(6));
end
fid = fopen(fullfile(here, 'results', sprintf('step1c_adapt_tau%03d.json', round(1000*tau_a))), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
