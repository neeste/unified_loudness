%RUN_BOOTSTRAP_DV  Bootstrap (B = 1000) of the pooled-vs-profile comparison per task.
%   Data points within each task are resampled with replacement; both DVs are refitted
%   by grid minimization on the resampled points (thresholds at every grid node are
%   stored by run_v6_fit; JND arrays by run_v6_step2_jnd); dBIC = BIC_pooled - BIC_profile.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
if ~exist('tag', 'var'), tag = 'v6'; end
if ~exist('jarr', 'var'), jarr = 'v6_step2_arrays.mat'; end
B = 1000; rand('seed', 42); randn('seed', 42);
Gp = load(fullfile(here, 'results', [tag '_pooled_fit_grid.mat'])); Gq = load(fullfile(here, 'results', [tag '_fit_grid.mat']));
D3 = V.D.viemeister; D4 = V.D.dau97a_nb; D5 = V.D.dau97a_fig9;
data = {D3.thr, D4.thr(1, :), D4.thr(2, :), D4.thr(3, :), D5.mean};
get = @(t, k) {t.step3, t.step4(1, :), t.step4(2, :), t.step4(3, :), t.masking}{k};
names = {'Viemeister TMTF', 'Dau 3-Hz band', 'Dau 31-Hz band', 'Dau 314-Hz band', 'Dau Fig. 9 masking', 'Intensity JNDs'};
dB = zeros(B, 6);
for k = 1:5
    y = data{k}; n = numel(y);
    Mp = cell2mat(cellfun(@(t) get(t, k), Gp.T(:), 'UniformOutput', false));   % nodes x n
    Mq = cell2mat(cellfun(@(t) get(t, k), Gq.T(:), 'UniformOutput', false));
    Ep = bsxfun(@minus, Mp, y) .^ 2; Eq = bsxfun(@minus, Mq, y) .^ 2;
    for b = 1:B
        ix = randi(n, 1, n);
        rp = min(mean(Ep(:, ix), 2)); rq = min(mean(Eq(:, ix), 2));
        dB(b, k) = n * log(max(rp, 1e-6)) - n * log(max(rq, 1e-6));     % same k for both DVs
    end
end
% JNDs: pooled mixed vs profile mixed (2 parameters each), refitted on each resample
J = load(fullfile(here, 'results', jarr)); lg = 10 .^ (-4:0.1:2); d = J.d; n = numel(d);
[SB, SX] = ndgrid(lg, lg); np = numel(SB);
Lq = zeros(np, n); Lp = zeros(np, n);
for g = 1:np
    s2 = SB(g)^2 * J.S .^ 2 + SX(g)^2 ./ max(J.Am, 1e-300);
    Lq(g, :) = log(1 ./ sqrt(sum(J.S .^ 2 ./ s2, 1)));
    Lp(g, :) = log(sqrt(SB(g)^2 * J.Sp .^ 2 + SX(g)^2 ./ J.Np) ./ abs(J.Sp));
end
Pq = exp(Lq); Pp = exp(Lp);
for b = 1:B
    ix = randi(n, 1, n); ld = log(d(ix));
    [~, gq] = min(mean(bsxfun(@minus, Lq(:, ix), ld) .^ 2, 2)); [~, gp] = min(mean(bsxfun(@minus, Lp(:, ix), ld) .^ 2, 2));
    rq = mean((Pq(gq, ix) - d(ix)) .^ 2); rp = mean((Pp(gp, ix) - d(ix)) .^ 2);
    dB(b, 6) = n * log(rp) - n * log(rq);
end
fprintf('\nBootstrap of dBIC (pooled - profile), B = %d; positive favours the profile\n', B);
res = struct();
for k = 1:6
    q = sort(dB(:, k)); ci = [q(round(0.025*B)), q(round(0.975*B))];
    fprintf('%-20s median %+6.1f  95%% CI [%+6.1f, %+6.1f]  P(dBIC > 0) = %.3f\n', names{k}, median(q), ci, mean(q > 0));
    res.(matlab.lang.makeValidName(names{k})) = struct('median', median(q), 'ci', ci, 'p_pos', mean(q > 0));
end
fid = fopen(fullfile(here, 'results', [tag '_bootstrap_dv.json']), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
