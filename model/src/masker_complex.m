function a = masker_complex(tt, f0, harms, m, seed)
%MASKER_COMPLEX  1 + sum of sinusoidal modulators at harms*f0, each depth m, random phases.
ul_rng_state(seed);
a = ones(size(tt));
for h = harms, a = a + m * sin(2*pi*h*f0*tt + 2*pi*rand); end
end
