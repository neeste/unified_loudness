%RUN_STEP1D_POSTCN  Duration effects from a long-term read-out integrated after NEA.
%   The front end and CLS read-out are those of uni_v2_setup (tau0 = 5 ms,
%   mean short-term loudness, CLS 1.64 dB). Duration effects come from a
%   separate read-out: leaky integration (tauL) of N(t)^p after NEA, then peak.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
durs = [0.005 0.010 0.020 0.050 0.100 0.200 0.500];
Lg = -20:1:110; FB = []; env = cell(size(durs));
for id = 1:numel(durs)
    ramp = min(0.0025, durs(id) / 2);
    x = uni_stim('tone', V.FS, durs(id), 0.3, 1000, ramp);
    x = [x, zeros(1, round((0.8 - durs(id)) * V.FS))];
    x = x(1:8*floor(numel(x)/8));
    [env{id}, FB] = uni_fb(x, FB);
end
if ~exist('grid_tp', 'var'), grid_tp = [0.05 1; 0.10 1; 0.05 2; 0.10 2; 0.05 3; 0.10 3; 0.20 3]; end
res = struct('tauL', {}, 'p', {}, 'thr_shift', {}, 'slope', {}, 'Lref', {}, 'loud_int', {});
fprintf('\nStep 1d: long-term read-out after NEA (tau0 = 5 ms, w0 = %.3f)\n', V.P.w0);
for ig = 1:size(grid_tp, 1)
    tauL = grid_tp(ig, 1); p = grid_tp(ig, 2);
    N = zeros(numel(durs), numel(Lg));
    for id = 1:numel(durs), N(id, :) = uni_loudness_postcn(env{id}, Lg, V.pt, V.cfs, V.dz, V.P, tauL, p); end
    inv = @(id, n) ul_np_interp(n, cummax(N(id, :)) + linspace(0, 1e-9, numel(Lg)), Lg);
    n_thr = ul_np_interp(5, Lg, N(end, :));
    thr = arrayfun(@(id) inv(id, n_thr), 1:numel(durs)) - 5;
    sl = polyfit(log10(durs(1:5)), thr(1:5), 1);
    Lref = 10:10:80; i200 = find(durs == 0.2); i5 = 1;
    li = arrayfun(@(L) inv(i5, ul_np_interp(L, Lg, N(i200, :))) - L, Lref);
    res(end+1) = struct('tauL', tauL, 'p', p, 'thr_shift', thr, 'slope', sl(1), 'Lref', Lref, 'loud_int', li); %#ok<SAGROW>
    fprintf('tauL %3.0f ms p %d | thr re 500 ms: %s| slope 5-100 ms %5.1f dB/dec | 5 vs 200 ms: %s\n', ...
        1000*tauL, p, sprintf('%5.1f ', thr), sl(1), sprintf('%4.1f ', li));
    fflush(stdout);
end
fprintf('Literature summary: threshold about -10 dB/decade to 100-300 ms; 5 vs 200 ms equal loudness about 10 dB near threshold, 15 to 20 dB at moderate levels.\n');
fid = fopen(fullfile(here, 'results', 'step1d_postcn.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
