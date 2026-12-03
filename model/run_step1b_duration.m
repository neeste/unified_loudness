%RUN_STEP1B_DURATION  Step 1 with the revised stage 4a and the mean read-out.
%   Intensity integration before Eq. 1 (tau_pre), loudness channel
%   tau0 = 5 ms, loudness = mean of NEA-pooled short-term loudness over the
%   time the tone is on (onset to offset plus 10 ms for filter delay).
%   w0 for each tau_pre is the step 0b fit. Predictions:
%     (a) threshold shift re 500 ms at constant loudness (500-ms tone at 5 dB SPL);
%     (b) 5-ms minus 200-ms equal-loudness level versus the 200-ms level.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified'));
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
S0 = jsondecode(fileread(fullfile(here, 'results', 'step0b_preint.json')));
if ~exist('pre_grid', 'var'), pre_grid = [0.005 0.010 0.020 0.050 0.100 0.200]; end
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
res = struct('tau_pre', {}, 'w0', {}, 'thr_shift', {}, 'thr_slope', {}, 'Lref', {}, 'loud_int', {});
fprintf('\nStep 1b: temporal integration at 1 kHz (integration before Eq. 1, mean read-out over the tone)\n');
for ip = 1:numel(pre_grid)
    sel = find(abs([S0.tau_pre] - pre_grid(ip)) < 1e-9, 1);
    P = uni_params('tau0', 0.005, 'tau_pre', pre_grid(ip), 'w0', S0(sel).w0);
    N = zeros(numel(durs), numel(Lg));
    for id = 1:numel(durs), N(id, :) = uni_loudness_peak(env{id}, Lg, pt, cfs, dz, P, 'mean', wins{id}); end
    inv = @(id, n) ul_np_interp(n, cummax(N(id, :)) + linspace(0, 1e-9, numel(Lg)), Lg);
    n_thr = ul_np_interp(5, Lg, N(end, :));
    thr = arrayfun(@(id) inv(id, n_thr), 1:numel(durs)) - 5;
    sl = polyfit(log10(durs(1:4)), thr(1:4), 1);
    Lref = 10:10:90; i200 = find(durs == 0.2); i5 = 1;
    li = arrayfun(@(L) inv(i5, ul_np_interp(L, Lg, N(i200, :))) - L, Lref);
    res(end+1) = struct('tau_pre', pre_grid(ip), 'w0', P.w0, 'thr_shift', thr, 'thr_slope', sl(1), 'Lref', Lref, 'loud_int', li); %#ok<SAGROW>
    fprintf('tau_pre %3.0f ms (w0 %.3f, CLS RMSE %.2f dB): threshold slope %.1f dB/decade; 5 ms re 500 ms %+.1f dB\n', ...
        1000*pre_grid(ip), P.w0, S0(sel).rmse, sl(1), thr(1));
    fprintf('     5-ms minus 200-ms equal loudness: %s\n', sprintf('%2.0f dB: %4.1f | ', [Lref; li]));
end
fid = fopen(fullfile(here, 'results', 'step1b_duration.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
