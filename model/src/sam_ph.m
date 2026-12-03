function y = sam_ph(c, n, tt, fm, m, ph)
%SAM_PH  SAM with starting phase ph on the first n samples of carrier c, level compensated.
y = c; y(1:n) = c(1:n) .* (1 + m * sin(2*pi*fm*tt + ph)) / sqrt(1 + m^2/2);
end
