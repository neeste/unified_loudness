%RUN_V3_FLORENTINE_CHECK  Predict Florentine et al. (1996) 1-kHz 5/30 and 30/200 ms equal-loudness
%   level differences with the long-term read-out fitted to Buus et al. (1999) (no refit).
%   Durations are treated as ERDs with 6.67-ms raised-cosine ramps (as in Buus 1999; assumption).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
F = jsondecode(fileread(fullfile(here, 'results', 'v3_duration_fit.json')));
D = V.D.flor96; P = V.P; P.mod_cfs = []; rmp = 0.00667;
durs = [0.005 0.030 0.200]; Lg = -10:1:130; a = exp(-1 / (F.tauL * 4000)); p = F.p;
pk = zeros(3, numel(Lg)); NT = cell(1, 3);
for d = 1:3
    dur = max(durs(d) - rmp, 0) + 2*rmp;    % ERD of raised-cosine ramps = steady + ramp
    ramp_d = rmp; if durs(d) < rmp, dur = 2*rmp; end
    x = uni_stim('tone', V.FS, dur, 0.3, 1000, ramp_d);
    x = [x, zeros(1, round((0.8 - dur) * V.FS))]; x = x(1:8*floor(numel(x)/8)); e = uni_fb(x, []);
    NT{d} = zeros(numel(Lg), size(e, 2));
    for il = 1:numel(Lg)
        R = uni_frontend(uni_rate(e, Lg(il), V.pt, P), 4000, V.cfs, P);
        Ns = V.dz * R.Ns; W = max(Ns ./ max(R.Mx, 1e-12), 1); NT{d}(il, :) = max(Ns .* W .^ (-P.w0), 0);
    end
    pk(d, :) = max(filter(1 - a, [1, -a], NT{d} .^ p, [], 2), [], 2).' .^ (1/p);
end
inv = @(d, n) ul_np_interp(n, cummax(pk(d, :)) + linspace(0, 1e-9, numel(Lg)), Lg);
% level axis = SPL of the shorter tone: delta = Ls - Ll where N_long(Ll) = N_short(Ls)
m530 = D.L530 - arrayfun(@(L) inv(2, ul_np_interp(L, Lg, pk(1, :))), D.L530);
m30200 = D.L30200 - arrayfun(@(L) inv(3, ul_np_interp(L, Lg, pk(2, :))), D.L30200);
r1 = sqrt(mean((m530 - D.d530) .^ 2)); r2 = sqrt(mean((m30200 - D.d30200) .^ 2));
fprintf('tauL %.0f ms, p %.1f\n5 vs 30 ms   L %s\n  data  %s\n  model %s | RMS %.1f dB\n', 1000*F.tauL, p, sprintf('%6.0f', D.L530), sprintf('%6.1f', D.d530), sprintf('%6.1f', m530), r1);
fprintf('30 vs 200 ms L %s\n  data  %s\n  model %s | RMS %.1f dB\n', sprintf('%6.0f', D.L30200), sprintf('%6.1f', D.d30200), sprintf('%6.1f', m30200), r2);
% Joint fit: Buus 1999 grid errors (from v3_duration_fit) plus these two Florentine curves, equal weight per data set
tg = F.tau_grid(:).'; pg = F.p_grid(:).'; EB = reshape(F.err_grid, numel(tg), numel(pg));
EJ = zeros(size(EB)); EF = EJ;
for it = 1:numel(tg)
    aa = exp(-1 / (tg(it) * 4000));
    for ip = 1:numel(pg)
        q = pg(ip); pq = zeros(3, numel(Lg));
        for d = 1:3, pq(d, :) = max(filter(1 - aa, [1, -aa], NT{d} .^ q, [], 2), [], 2).' .^ (1/q); end
        iv = @(d, n) ul_np_interp(n, cummax(pq(d, :)) + linspace(0, 1e-9, numel(Lg)), Lg);
        a1 = D.L530 - arrayfun(@(L) iv(2, ul_np_interp(L, Lg, pq(1, :))), D.L530);
        a2 = D.L30200 - arrayfun(@(L) iv(3, ul_np_interp(L, Lg, pq(2, :))), D.L30200);
        EF(it, ip) = sqrt((mean((a1 - D.d530) .^ 2) + mean((a2 - D.d30200) .^ 2)) / 2);
        EJ(it, ip) = sqrt((EB(it, ip)^2 + EF(it, ip)^2) / 2);
    end
end
[ej, k] = min(EJ(:)); [it, ip] = ind2sub(size(EJ), k);
fprintf('\nJoint fit (Buus 1999 + Florentine 1996): tauL %.0f ms, p %.1f, joint RMS %.2f dB (Buus 1999 %.2f, Florentine %.2f)\n', 1000*tg(it), pg(ip), ej, EB(it, ip), EF(it, ip));
[ef, k2] = min(EF(:)); [it2, ip2] = ind2sub(size(EF), k2);
fprintf('Florentine-only best: tauL %.0f ms, p %.1f, RMS %.2f dB\n', 1000*tg(it2), pg(ip2), ef);
res = struct('joint_tauL', tg(it), 'joint_p', pg(ip), 'joint_rms', ej, 'joint_rms_buus', EB(it, ip), 'joint_rms_flor', EF(it, ip), 'm530', m530, 'm30200', m30200, 'rms530', r1, 'rms30200', r2);
fid = fopen(fullfile(here, 'results', 'v3_florentine_check.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
