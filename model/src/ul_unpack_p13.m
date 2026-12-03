function pt = ul_unpack_p13(th, cfs, u_clamp)
%UL_UNPACK_P13  Per-channel periphery parameters from the 13-parameter vector.
%   th = [g0 g1 g2 g3 a0 a1 b0 b1 c0 c1 alpha log10(I0) log10(C)]
%   cfs     : channel CFs (Hz), u = log10(cf/1000)
%   u_clamp : u clamped to [log10(0.25), log10(4)] for the gain cubic
%   Port of unpack_p13() in SuppPub3.py. Clipping bounds are as in the Python.
u = log10(cfs(:).' / 1000);
logG = th(1) + th(2)*u_clamp + th(3)*u_clamp.^2 + th(4)*u_clamp.^3;
pt.G = 10 .^ min(max(logG, -0.8), 0.5);
pt.a = min(max(th(5) + th(6)*u, 0.5), 2.0);
pt.b = min(max(th(7) + th(8)*u, 0.002), 0.05);
pt.c = min(max(th(9) + th(10)*u, -5e-5), -1e-7);
pt.alpha = th(11);
pt.I0 = 10 ^ th(12);
pt.C = 10 ^ th(13);
end
