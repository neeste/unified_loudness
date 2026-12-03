function f = ul_erbrate2hz(z)
%UL_ERBRATE2HZ  Inverse of ul_hz2erbrate.
f = (10 .^ (z / 21.4) - 1) * 1000 / 4.37;
end
