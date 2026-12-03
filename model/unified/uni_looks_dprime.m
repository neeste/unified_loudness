function dp = uni_looks_dprime(Q, sigma0, sigmam, gam)
%UNI_LOOKS_DPRIME  d'^2 = sum over blocks of nl * dmu' (s^2 I + C)^-1 dmu, with s^2 = sigma0^2 for the
%   dc block and sigmam^2 / L for a channel (internal noise independent per segment, so a look of
%   L segments has variance sigmam^2 / L). Blocks (channels) are treated as independent.
if nargin < 4, gam = 1; end   % look noise variance sigmam^2 / L^gam (1: noise per segment; 0: per look)
d2 = 0;
for b = 1:numel(Q)
    if isempty(Q(b).dmu), continue; end
    if Q(b).isdc, s2 = sigma0^2; else, s2 = sigmam^2 / Q(b).L ^ gam; end
    A = Q(b).C + s2 * eye(numel(Q(b).dmu));
    d2 = d2 + Q(b).nl * (Q(b).dmu.' * (A \ Q(b).dmu));
end
dp = sqrt(max(d2, 0));
end
