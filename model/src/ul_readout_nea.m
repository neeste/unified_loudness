function N = ul_readout_nea(s, dz, w0, mu0, sig_w)
%UL_READOUT_NEA  Eq. (2): neural-ensemble averaging across CF.
%   N = Nsum * W^(-w) with Nsum = dz*sum_k s_k and W = max(Nsum/max_k s_k, 1),
%   i.e. N = Nsum^(1-w) * (max_k s_k)^w when W >= 1.
%   M1a: constant w = w0. M1b: w = w0*exp(-((log10 Nsum - mu0)/sig_w)^2).
%   Channels are in the last dimension of s.
sz = size(s); s2 = reshape(s, [], sz(end));
Ns = dz * sum(s2, 2);
W = max(Ns ./ max(max(s2, [], 2), 1e-12), 1);
if nargin < 4 || isempty(mu0)
    w = w0;
else
    w = w0 * exp(-((log10(max(Ns, 1e-9)) - mu0) / sig_w) .^ 2);
end
N = reshape(Ns .* W .^ (-w), [sz(1:end-1), 1]);
end
