function y = ul_apply_mfb(s, mfb, mfb_cfs, kappa, fm_cut, beta)
%UL_APPLY_MFB  M3a/M4b/M5 modulation-dependent rate scaling.
%   s   : (..., 60) mean rates
%   mfb : (..., 60, 12) normalized modulation power per MFB band
%   y = s ./ (1 + kappa * (max(s,0.1)/10)^beta * m_eff), with
%   m_eff = sqrt(sum_b mfb_b / (1 + (f_b/fm_cut)^2)).
wt = 1 ./ (1 + (mfb_cfs(:) / max(fm_cut, 5)) .^ 2);    % 12 x 1
sz = size(s);
s2 = reshape(s, [], sz(end));
m2 = reshape(mfb, [], numel(mfb_cfs));
m_eff = reshape(sqrt(max(m2 * wt, 0)), size(s2));
y = s2 ./ (1 + kappa * ((max(s2, 0.1) / 10) .^ beta) .* m_eff);
y = reshape(y, sz);
end
