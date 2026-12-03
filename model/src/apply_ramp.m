function x = apply_ramp(x, fs, ramp)
%APPLY_RAMP  Raised-cosine onset and offset ramps on the nonzero part of x.
nz = find(x ~= 0); a = nz(1); b = nz(end);
nr = round(ramp * fs); w = 0.5 * (1 - cos(pi * (0:nr-1) / nr));
x(a:a+nr-1) = x(a:a+nr-1) .* w; x(b-nr+1:b) = x(b-nr+1:b) .* fliplr(w);
end
