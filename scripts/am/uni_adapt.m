function y = uni_adapt(s, fs, P)
%UNI_ADAPT  Adaptation stage between the instantaneous compression (Eq. 1) and the
%   per-CF channels that feed NEA (loudness channel and modulation channels both see y).
%   P.ad_type:
%     'none'
%     'ff'    feed-forward divisive: y = (1+g) s^2 / (s + g LP_tau(s)); steady state y = s.
%             For small modulation the envelope gain is 1 at DC and (1+2g)/(1+g) above
%             1/(2 pi tau): a shelf whose corner does not depend on level.
%     'diff'  diffusion synapse, Neely and Rasetshwane (2017) Eqs. 7-9: dr1/dt = -qd rn + qr (1 - r1),
%             r2 = clip(r1,0,1), rn = r2^a vn, vn = s / vnorm. Output scaled by vnorm so that
%             y ~ s at low drive. Raw (steady state compressive) unless P.ad_ss = 1, in which
%             case y is divided by the static steady-state gain r_ss(vn)^a (steady state y = s).
%   P.ad_g, P.ad_tau ('ff'); P.ad_vnorm, P.ad_ss, P.ad_qs (rate scale of qd and qr) ('diff').
if ~isfield(P, 'ad_type') || strcmp(P.ad_type, 'none'), y = s; return; end
switch P.ad_type
    case 'ff'
        aa = exp(-1 / (P.ad_tau * fs));
        a = filter(1 - aa, [1, -aa], s, [], 2);
        y = (1 + P.ad_g) * s .^ 2 ./ max(s + P.ad_g * a, 1e-12);
    case 'diff'
        qd = 1.906; qr = 17.52; aex = 10.78;
        if isfield(P, 'ad_qs'), qd = qd * P.ad_qs; qr = qr * P.ad_qs; end   % time-scale factor (ad_qs 10: 1/qr = 5.7 ms)
        vn = max(s, 0) / P.ad_vnorm; dt = 1 / fs; sz = size(vn); T = sz(end);
        V2 = reshape(vn, [], T); rn = zeros(size(V2));
        % start from the steady state of the first sample (no artificial onset from r1 = 1
        % when the stimulus starts at a nonzero rate; envelopes here start at 0 anyway)
        r1 = rss(V2(:, 1), qd, qr, aex);
        for it = 1:T
            r2 = min(max(r1, 0), 1); rn(:, it) = r2 .^ aex .* V2(:, it);
            r1 = r1 + dt * (qr * (1 - r1) - qd * rn(:, it));
        end
        if isfield(P, 'ad_ss') && P.ad_ss
            rn = rn ./ max(rss(V2, qd, qr, aex) .^ aex, 1e-12);
        end
        y = reshape(rn * P.ad_vnorm, sz);
    case 'dn'
        % per-CF divisive normalization (JASA EL Eq. 3) at every sample, q = P.ad_dn = [p sigma log10 s0]
        z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60); dz = z(2) - z(1);
        y = dn_stage(s.', dz, abs(z(:) - z(:).'), P.ad_dn(1), P.ad_dn(2), P.ad_dn(3)).';
    case 'dng'
        % fiber groups (high-SR x1 = s/(1+s/Asat), low-SR x2 = w s), each through Eq. 3 DN with its own
        % group's pool and one s0; P.ad_dng = [p sigma log10 s0 Asat w]; P.ad_grp 0 = y1 + y2, 1 = y1, 2 = y2
        q = P.ad_dng; z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60); dz = z(2) - z(1); zd = abs(z(:) - z(:).');
        sp = max(s, 0).'; if numel(q) > 5, sp = sp + q(6); end; y = 0;   % q(6): spontaneous rate r (frozen ID read-out)
        if P.ad_grp ~= 2, y = y + dn_stage(sp ./ (1 + sp / q(4)), dz, zd, q(1), q(2), q(3)); end
        if P.ad_grp ~= 1, y = y + dn_stage(q(5) * sp, dz, zd, q(1), q(2), q(3)); end
        y = y.';
    otherwise
        error('uni_adapt:type', 'unknown ad_type %s', P.ad_type);
end
end
function r = rss(v, qd, qr, a)
% steady state of r1: qr (1 - r) = qd r^a v, solved by bisection on (0, 1]
lo = zeros(size(v)); hi = ones(size(v));
for k = 1:40
    m = (lo + hi) / 2; f = qr * (1 - m) - qd * m .^ a .* v;
    lo(f > 0) = m(f > 0); hi(f <= 0) = m(f <= 0);
end
r = (lo + hi) / 2;
end
