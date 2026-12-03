function N = ul_readout_vcn(s, dz, zdist, gamma, sigma_erb, E_th, E_sat)
%UL_READOUT_VCN  M2a/M2b: local subtractive wideband inhibition (sub-WBI).
%   N = dz * sum_k max(s_k - gamma*drive_k/(1 + E_k/E_sat), 0), where E_k is
%   the Gaussian-weighted (sigma in ERB) sum of s, or the total sum when
%   sigma > 40, and drive = E^2/(E_th + E) when E_th > 0, else E.
if nargin < 6, E_th = 0; end
if nargin < 7, E_sat = 1e9; end
sz = size(s); s2 = reshape(s, [], sz(end));
if sigma_erb > 40
    E_wb = repmat(dz * sum(s2, 2), 1, sz(end));
else
    E_wb = dz * (s2 * exp(-0.5 * (zdist / sigma_erb) .^ 2).');
end
if E_th > 0, drive = (E_wb .^ 2) ./ (E_th + E_wb); else, drive = E_wb; end
N = dz * sum(max(s2 - gamma * drive ./ (1 + E_wb / E_sat), 0), 2);
N = reshape(N, [sz(1:end-1), 1]);
end
