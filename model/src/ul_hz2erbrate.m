function z = ul_hz2erbrate(f)
%UL_HZ2ERBRATE  Glasberg and Moore (1990) ERB-rate (Cams).
z = 21.4 * log10(4.37 * f / 1000 + 1);
end
