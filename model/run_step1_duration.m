%RUN_STEP1_DURATION  Validation step 1: temporal integration of threshold and loudness from one tau0.
%   1-kHz tones of 5 to 500 ms (2.5-ms ramps, shorter for the shortest
%   tones). Loudness = peak of NEA-pooled short-term loudness (the read-out
%   that passed step 0 for tau0 >= 200 ms). w0 for each tau0 is the step 0
%   fit. Two predictions per tau0:
%     (a) threshold shift re 500 ms, assuming constant loudness at threshold
%         (reference: 500-ms tone at 5 dB SPL);
%     (b) loudness integration: level difference between a 5-ms tone and an
%         equally loud 200-ms tone, versus the 200-ms tone level.
%   No digitized data are in SuppPub2.xlsx for these tasks. The comparison
%   values printed are approximate literature summaries (see README), not data.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified'));
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
S0 = jsondecode(fileread(fullfile(here, 'results', 'step0_cls_gate.json')));
if ~exist('tau_grid', 'var'), tau_grid = [0.050 0.100 0.200 0.500]; end
FS = 32000;
z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60); cfs = ul_erbrate2hz(z); dz = z(2) - z(1);
u = log10(cfs / 1000); uc = min(max(u, log10(0.25)), log10(4));
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', cfs, uc);
durs = [0.005 0.010 0.020 0.050 0.100 0.200 0.500];
Lg = -20:1:110;
FB = [];
env = cell(size(durs));
for id = 1:numel(durs)
    ramp = min(0.0025, durs(id) / 2);
    x = uni_stim('tone', FS, durs(id), 0.3, 1000, ramp);
    x = [x, zeros(1, round((0.5 - durs(id)) * FS))];     % same buffer length for all
    x = x(1:8*floor(numel(x)/8));
    [env{id}, FB] = uni_fb(x, FB);
end
res = struct('tau0', {}, 'w0', {}, 'thr_shift', {}, 'Lref', {}, 'loud_int', {});
fprintf('\nStep 1: temporal integration at 1 kHz (peak read-out)\n');
for it = 1:numel(tau_grid)
    sel = find(abs([S0.tau0] - tau_grid(it)) < 1e-9 & strcmp({S0.read}, 'max'), 1);
    if isempty(sel), w0 = 0.619; else, w0 = S0(sel).w0; end
    P = uni_params('tau0', tau_grid(it), 'w0', w0);
    N = zeros(numel(durs), numel(Lg));
    for id = 1:numel(durs), N(id, :) = uni_loudness_peak(env{id}, Lg, pt, cfs, dz, P); end
    inv = @(id, n) ul_np_interp(n, cummax(N(id, :)) + linspace(0, 1e-9, numel(Lg)), Lg);
    % (a) threshold shift re 500 ms at constant loudness N(500 ms, 5 dB)
    n_thr = ul_np_interp(5, Lg, N(end, :));
    thr = arrayfun(@(id) inv(id, n_thr), 1:numel(durs)) - 5;
    % (b) 5-ms versus 200-ms equal loudness
    Lref = 10:10:90;
    i200 = find(durs == 0.2); i5 = find(durs == 0.005);
    li = arrayfun(@(L) inv(i5, ul_np_interp(L, Lg, N(i200, :))) - L, Lref);
    res(end+1) = struct('tau0', tau_grid(it), 'w0', w0, 'thr_shift', thr, 'Lref', Lref, 'loud_int', li); %#ok<SAGROW>
    fprintf('\ntau0 = %3.0f ms (w0 = %.3f)\n', 1000*tau_grid(it), w0);
    fprintf('  (a) threshold re 500 ms:   %s\n', sprintf('%4.0f ms %+5.1f | ', [1000*durs; thr]));
    slope = polyfit(log10(durs(1:4)), thr(1:4), 1);
    fprintf('      slope 5 to 50 ms: %.1f dB/decade\n', slope(1));
    fprintf('  (b) 5-ms minus 200-ms equal-loudness level: %s\n', sprintf('%2.0f dB: %4.1f | ', [Lref; li]));
end
fprintf('\nApproximate literature summaries (not data from this project):\n');
fprintf('  threshold: about -10 dB/decade (3 dB per doubling) up to 100 to 300 ms;\n');
fprintf('  loudness 5 vs 200 ms: roughly 10 dB near threshold, largest (15 to 20 dB) at moderate levels.\n');
fid = fopen(fullfile(here, 'results', 'step1_duration.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
