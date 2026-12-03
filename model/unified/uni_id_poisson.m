function [jnd, I] = uni_id_poisson(A0, A1, h, T, P)
%UNI_ID_POISSON  Intensity-discrimination JND (dB) from Poisson spike-count noise on two fiber groups.
%   A0, A1 : loudness-channel rate L0 (rate units) at levels L and L + h (dB), either
%            P.id_time = 'sample' (default): 60 x nt x ntok time series over the observation window; DN is
%              applied at every sample and the outputs averaged over the window (parameters P.id_dng).
%            P.id_time = 'mean': 60 x ntok window means; DN applied to the means (P.id_dng_mean); exact only
%              for steady stimuli.
%   T      : observation window (s).  P: uni_params.
%   Spontaneous rate P.id_spont (rate units of A, 'dng' only) is added to A before the groups.
%   Fiber groups per CF: high-SR x1 = A/(1 + A/Asat) (saturating), low-SR x2 = w A.
%   P.id_read = 'dng' (Version 12 default): each group passes through the Eq. 3 divisive normalization
%     (P.dn_p, P.dn_sigma, P.dn_log_s0; each group normalized by its own group's pooled rate) before
%     spike generation.  P.id_read = 'sat2': no DN on the groups (step-3 joint set).
%   Counts are Poisson with mean c y T_eff, T_eff = T Tm / (T + Tm).  d'^2 per dB = c T_eff sum_g sum_k S^2 y,
%   S = d ln y / dL; JND = 1 / sqrt(c T_eff I) (I averaged over tokens).
%   Fits (Houtsma, Florentine 1 kHz, Viemeister 950 Hz; per-study scales 0.69 and 1.12 for 'dng',
%   0.727 and 1.089 for 'sat2'): 'dng' with id_spont 0.1, per sample: 0.10 / 0.52 / 0.34 dB RMS (scales 0.747, 1.228);
%   window means: 0.10 / 0.45 / 0.34 (scales 0.716, 1.166), 'sat2' 0.12 / 0.47 / 0.30.
ps = ~isfield(P, 'id_time') || strcmp(P.id_time, 'sample');
if ps, A0 = reshape(A0, 60, size(A0, 2), []); A1 = reshape(A1, 60, size(A1, 2), []); end
switch P.id_read
    case 'dng',  if ps, q = P.id_dng; else, q = P.id_dng_mean; end
    case 'sat2', q = P.id_sat2;
    otherwise, error('uni_id_poisson:read', 'unknown id_read %s', P.id_read);
end
c = q(1); Tm = q(2); Asat = q(3); w = q(4); Te = T * Tm / (T + Tm);
rsp = 0; if strcmp(P.id_read, 'dng') && isfield(P, 'id_spont'), rsp = P.id_spont; end
z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60); dz = z(2) - z(1);
W = exp(-0.5 * (abs(z(:) - z(:).') / P.dn_sigma) .^ 2); s0 = 10 ^ P.dn_log_s0;
I = 0; if ps, ntok = size(A0, 3); else, ntok = size(A0, 2); end
for t = 1:ntok
    if ps, a0_ = A0(:, :, t); a1_ = A1(:, :, t); else, a0_ = A0(:, t); a1_ = A1(:, t); end
    Y0 = groups(max(a0_, 0)); Y1 = groups(max(a1_, 0));
    Y0 = cellfun(@(y) mean(y, 2), Y0, 'UniformOutput', false); Y1 = cellfun(@(y) mean(y, 2), Y1, 'UniformOutput', false);
    for g = 1:2
        S = (log(Y1{g}) - log(Y0{g})) / h; I = I + sum(S .^ 2 .* Y0{g}) / ntok;
    end
end
jnd = 1 ./ sqrt(c * Te * max(I, 1e-300));
    function Y = groups(A)
        A = max(A + rsp, 1e-12); Y = {A ./ (1 + A / Asat), w * A};
        if strcmp(P.id_read, 'dng')
            for k = 1:2
                x = Y{k}; E = max(dz * (W * x), 1e-12); Y{k} = x .* ((x + s0) ./ (E + s0)) .^ (P.dn_p - 1);
            end
        end
    end
end
