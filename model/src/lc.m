function y = lc(c, n, e)
%LC  Apply envelope e to the first n samples of carrier c and equate rms to the carrier (level compensation).
y = c; seg = c(1:n) .* e; y(1:n) = seg * sqrt(sum(c(1:n) .^ 2) / max(sum(seg .^ 2), 1e-30));
end
