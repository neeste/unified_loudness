function V = uni_v2_setup(here)
%UNI_V2_SETUP  Shared configuration for the v2 validation runs against digitized data.
%   Accepted design (2026-11-30): v14 periphery fixed; mean short-term
%   loudness read-out (tau0 = 5 ms, w0 from the step 0 fit, CLS 1.64 dB);
%   profile read-out (no pooling before the decision) for modulation tasks,
%   with the pooled NEA variant reported alongside; no adaptation.
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified')); addpath(fullfile(here, 'data_lit'));
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
S0 = jsondecode(fileread(fullfile(here, 'results', 'step0_cls_gate.json')));
sel = find(abs([S0.tau0] - 0.005) < 1e-9 & strcmp({S0.read}, 'mean'), 1);
V.P = uni_params('tau0', 0.005, 'l_read', 'mean', 'w0', S0(sel).w0, 'wm', S0(sel).w0);
V.cls_rmse = S0(sel).rmse;
V.FS = 32000;
z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60);
V.cfs = ul_erbrate2hz(z); V.dz = z(2) - z(1);
uc = min(max(log10(V.cfs / 1000), log10(0.25)), log10(4));
V.pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', V.cfs, uc);
V.D = lit_data();
end
