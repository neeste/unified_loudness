function s = uni_rate(env, L_spl, pt, P)
%UNI_RATE  Eq. (1) rate with optional pre-compression integration and post-compression adaptation.
%   If P.tau_pre > 0, the envelope intensity env^2 in each CF is passed
%   through a first-order lowpass (time constant tau_pre, 4-kHz rate) and
%   the square root is used as the envelope that enters Eq. (1). With
%   tau_pre = 0 this is ul_periph_rate (the published sample-by-sample
%   compression). env is 60 x T.
if isfield(P, 'tau_pre') && P.tau_pre > 0
    a = exp(-1 / (P.tau_pre * 4000));
    env = sqrt(max(filter(1 - a, [1, -a], env .^ 2, [], 2), 0));
end
s = ul_periph_rate(env, L_spl, pt);
% Feed-forward divisive adaptation after the instantaneous compression:
%   y = s * (1 + g) / (1 + g * a/s),  a = lowpass of s with time constant tau_a.
% At onset (a = 0) y = (1 + g) s, an overshoot; in the steady state (a = s)
% y = s, so steady-state loudness growth and the fixed periphery are kept.
if isfield(P, 'adapt_g') && P.adapt_g > 0
    aa = exp(-1 / (P.tau_a * 4000));
    a = filter(1 - aa, [1, -aa], s, [], 2);
    s = (1 + P.adapt_g) * s .^ 2 ./ max(s + P.adapt_g * a, 1e-12);
end
end
