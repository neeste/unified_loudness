function dv_table(tag)
%DV_TABLE  Per-task comparison of pooled and profile DVs from the fit grids of run_v6_fit.
%   Per task: best RMS over the grid (3 parameters each: c, Aint, sigma_m), BIC with
%   n points per task, BIC = n ln(RMS^2) + 3 ln n; and RMS at the joint (all-task) fit.
names = {'Viemeister TMTF', 'Dau 3-Hz band', 'Dau 31-Hz band', 'Dau 314-Hz band', 'Dau Fig. 9 masking'};
n = [9 8 8 8 12];
here = fileparts(fileparts(mfilename('fullpath')));
G = {load(fullfile(here, 'results', [tag '_pooled_fit_grid.mat'])), load(fullfile(here, 'results', [tag '_fit_grid.mat']))};
fprintf('\n%s: task | pooled RMS, BIC | profile RMS, BIC | dBIC (pooled - profile) | joint-fit RMS pooled, profile\n', tag);
J = cell(1, 2);
for v = 1:2
    o = mean(G{v}.E, 4); [~, k] = min(o(:)); [a, b, c] = ind2sub(size(o), k); J{v} = sqrt(squeeze(G{v}.E(a, b, c, :))).';
end
for t = 1:5
    r = zeros(1, 2);
    for v = 1:2, e = G{v}.E(:, :, :, t); r(v) = sqrt(min(e(:))); end
    B = n(t) * log(r .^ 2) + 3 * log(n(t));
    fprintf('%-20s | %5.2f %6.1f | %5.2f %6.1f | %+6.1f | %5.2f %5.2f\n', names{t}, r(1), B(1), r(2), B(2), B(1) - B(2), J{1}(t), J{2}(t));
end
end
