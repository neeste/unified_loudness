function R = uni_frontend(s, fs, cfs, P, win)
%UNI_FRONTEND  Stages 4a to 4c for one stimulus: CF-by-modulation-channel array.
%   R = uni_frontend(s, fs, cfs, P, win)
%   s   : 60 x T instantaneous rate from Eq. (1) (ul_periph_rate)
%   fs  : sample rate of s (Hz)
%   cfs : channel CFs (Hz)
%   win : logical 1 x T analysis window (default: whole stimulus)
%   Returns
%     R.Ns, R.Mx : 1 x T across-CF sum (times dz omitted) and maximum of the
%                  lowpassed loudness channel, so that NEA pooling with any
%                  w0 can be done later without recomputing (uni_pool_loudness)
%     R.dc       : 60 x 1 mean of the loudness channel in the window
%     R.A        : 60 x J normalized envelope power, NaN where fm > CF/cf_ratio
[K, T] = size(s);
if nargin < 5 || isempty(win), win = true(1, T); end

% 4a. Loudness channel: first-order lowpass, time constant tau0
a0 = exp(-1 / (P.tau0 * fs));
L0 = filter(1 - a0, [1, -a0], s, [], 2);
R.Ns = sum(L0, 1);
R.Mx = max(L0, [], 1);
if isfield(P, 'l_pool') && strcmp(P.l_pool, 'dn')
    % Local divisive normalization (Eq. 3) at every sample. To keep uni_pool_loudness unchanged,
    % Ns holds the DN-pooled loudness divided by dz and Mx is Inf, so that W = 1 and the pooled
    % loudness equals dz*Ns. The linear sum is kept in R.Ns_lin.
    z = ul_hz2erbrate(cfs(:)); dzc = z(2) - z(1);
    R.Ns_lin = R.Ns;
    R.Ns = ul_readout_dn_eq2(L0.', dzc, abs(z - z.'), P.dn_p, P.dn_sigma, P.dn_log_s0).' / dzc;
    R.Mx = inf(size(R.Ns));
end
R.dc = mean(L0(:, win), 2);
R.pk = max(L0(:, win), [], 2);      % per-CF peak (profile variant)

% 4b. Modulation channels: envelope lowpass, then complex one-pole resonators
J = numel(P.mod_cfs);
R.A = nan(K, J);
if J > 0
    % First-order Butterworth (bilinear) as butter(1, env_lp/(fs/2)) in AMT modfilterbank
    Kb = tan(pi * P.env_lp / fs);
    x = filter([Kb Kb] / (1 + Kb), [1, (Kb - 1) / (1 + Kb)], s, [], 2);
    if isfield(P, 'mfb_adapt_g') && P.mfb_adapt_g > 0
        % feed-forward adaptation of the MFB input only (loudness channel unchanged):
        % y = (1 + g) x^2 / (x + g LP(x)), steady state preserved, onsets emphasized
        aa = exp(-1 / (P.mfb_adapt_tau * fs)); lpx = filter(1 - aa, [1, -aa], x, [], 2);
        x = (1 + P.mfb_adapt_g) * x .^ 2 ./ max(x + P.mfb_adapt_g * lpx, 1e-12);
    end
    if isfield(P, 'mfb_diff_vnorm') && P.mfb_diff_vnorm > 0
        % diffusion adaptation, Neely and Rasetshwane (2017) Eqs. 7-9, MFB input only:
        % dr1/dt = -qd rn + qr (1 - r1), r2 = clip(r1, 0, 1), rn = r2^a vn, vn = x / vnorm.
        % Forward Euler at fs; output rescaled per CF to keep the window mean of x.
        qd = 1.906; qr = 17.52; aex = 10.78;
        if isfield(P, 'mfb_diff_q'), qd = P.mfb_diff_q(1); qr = P.mfb_diff_q(2); aex = P.mfb_diff_q(3); end
        vn = max(x, 0) / P.mfb_diff_vnorm; dt = 1 / fs; [Kx, Tx] = size(vn); rn = zeros(Kx, Tx);
        r1 = ones(Kx, 1);
        for it = 1:Tx
            r2 = min(max(r1, 0), 1); rn(:, it) = r2 .^ aex .* vn(:, it);
            r1 = r1 + dt * (qr * (1 - r1) - qd * rn(:, it));
        end
        sc = mean(x(:, win), 2) ./ max(mean(rn(:, win), 2), 1e-12);
        x = bsxfun(@times, rn, sc);
    end
    if isfield(P, 'mfb_dau_loops') && P.mfb_dau_loops
        % Dau et al. (1996) five feedback loops, tau 5, 50, 129, 253, 500 ms, MFB input only;
        % output rescaled per CF to keep the window mean of x
        tl = [0.005 0.05 0.129 0.253 0.5]; xmin = P.mfb_dau_min; y = max(x, xmin); [Kx, Tx] = size(y);
        for il = 1:5
            b = exp(-1 / (tl(il) * fs));
            st = repmat(sqrt(xmin ^ (1 / 2^(il-1))), Kx, 1);
            for it = 1:Tx
                y(:, it) = y(:, it) ./ st; st = b * st + (1 - b) * y(:, it);
            end
        end
        sc = mean(x(:, win), 2) ./ max(mean(y(:, win), 2), 1e-12);
        x = bsxfun(@times, y, sc);
    end
    xs = x;                                          % lowpassed rate (SFIE input)
    x = bsxfun(@minus, x, mean(x(:, win), 2));       % remove the DC in the window
    for j = 1:J
        fm = P.mod_cfs(j);
        bw = fm / P.mod_Q;
        p = exp(-pi * bw / fs) * exp(1i * 2*pi * fm / fs);
        g = 1 - abs(p);   % AMT efilt: b = 1 - e0, a = [1, -e0*exp(1i*w0)], e0 = exp(-bw/2)
        if isfield(P, 'mfb_type') && strcmp(P.mfb_type, 'sfie')
            % IC stage, SFIE-like (after Nelson and Carney 2004): alpha-function excitation
            % minus delayed, slower, alpha-function inhibition, half-wave rectified. Driven by
            % the per-CF rate (not DC-removed). tau_ex = 0.09/BMF puts the rate-MTF peak at BMF.
            if j == 1
                xin = xs;
                if isfield(P, 'sfie_cn') && P.sfie_cn
                    % CN SFIE stage (Nelson and Carney 2004 values): tau_ex 0.5 ms, tau_inh 2 ms,
                    % delay 1 ms, A_ex 1.5, S_inh 0.6
                    xin = uni_sfie(xs, 0.0005, 0.002, round(0.001 * fs), 1.5, 0.6, fs);
                end
            end
            te = P.sfie_c / fm;
            ic = uni_sfie(xin, te, P.sfie_ti * te, round(P.sfie_d * te * fs), 1, P.sfie_S, fs);
            q = ic; nrm = max(R.dc, 1e-12);          % rate, normalized by the loudness-channel mean
        elseif isfield(P, 'mod_hp_ratio') && any(P.mod_hp_ratio > 0)
            % highpass at fc = ratio * fm (nh cascaded first-order sections) before the pole; total
            % gain 1 at fm. mod_hp_ratio and mod_hp_order may be scalars or one value per channel.
            hr = P.mod_hp_ratio(min(j, numel(P.mod_hp_ratio))); nh = 1;
            if isfield(P, 'mod_hp_order'), nh = P.mod_hp_order(min(j, numel(P.mod_hp_order))); end
            r = exp(-2*pi * hr * fm / fs); num = 1; den = [1, -p];
            for ih = 1:nh, num = conv(num, [1, -1]); den = conv(den, [1, -r]); end
            zm = exp(1i * 2*pi * fm / fs);
            g1 = 1 / abs(polyval(num, zm) / polyval(den, zm) * zm ^ (numel(den) - numel(num)));
            y = filter(g1 * num, den, x, [], 2);
        elseif isfield(P, 'mod_dc0') && P.mod_dc0
            % zero at DC: (1 - z^-1) before the pole, gain renormalized to 1 at fm
            wz = 2*pi * fm / fs; g = g / abs(1 - exp(-1i * wz));
            y = filter(g * [1, -1], [1, -p], x, [], 2);
        else
            y = filter(g, [1, -p], x, [], 2);
        end
        if ~(isfield(P, 'mfb_type') && strcmp(P.mfb_type, 'sfie'))
            % 2*|y|^2: a real cosine of amplitude m has power m^2/2 and the
            % complex filter keeps only its positive-frequency half.
            q = 2 * abs(y) .^ 2; nrm = max(R.dc .^ 2, 1e-12);
        end
        if isfield(P, 'seg_s') && P.seg_s > 0
            % envelope power in consecutive segments of the window (for a fitted decision window)
            iw = find(win); L = round(P.seg_s * fs); ns = floor(numel(iw) / L);
            if j == 1, R.Aseg = nan(K, J, ns); end
            ps = reshape(mean(reshape(q(:, iw(1:ns*L)), K, L, ns), 2), K, ns);
            As = bsxfun(@rdivide, ps, nrm);
            As(fm > cfs(:) / P.cf_ratio, :) = NaN;
            R.Aseg(:, j, :) = reshape(As, K, 1, ns);
        end
        % 4c. Normalize by the loudness-channel mean (squared for power)
        Aj = mean(q(:, win), 2) ./ nrm;
        Aj(fm > cfs(:) / P.cf_ratio) = NaN;
        R.A(:, j) = Aj;
    end
end
end
