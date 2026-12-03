function y = ul_np_interp(x, xp, fp)
%UL_NP_INTERP  Linear interpolation with numpy.interp semantics.
%   xp must be non-decreasing; repeated xp values are allowed. Values below
%   xp(1) return fp(1) and values at or above xp(end) return fp(end).
%   interp1 cannot be used because it rejects repeated sample points.
xp = xp(:).'; fp = fp(:).';
n = numel(xp);
y = zeros(size(x));
for i = 1:numel(x)
    xi = x(i);
    if isnan(xi), y(i) = NaN;
    elseif xi < xp(1), y(i) = fp(1);
    elseif xi >= xp(n), y(i) = fp(n);
    else
        j = find(xp <= xi, 1, 'last');        % xp(j) <= xi < xp(j+1)
        s = (fp(j+1) - fp(j)) / (xp(j+1) - xp(j));
        y(i) = s * (xi - xp(j)) + fp(j);
    end
end
end
