function y = car_mod(c, n, tt, fm, m)
%CAR_MOD  Apply SAM (depth m, rate fm) to the first n samples of carrier c (no level compensation).
y = c;
y(1:n) = c(1:n) .* (1 + m * sin(2*pi*fm*tt));
end
