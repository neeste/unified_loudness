function dp = uni_wb_dprime(Q, sigma0, sigmam)
%UNI_WB_DPRIME  d' = sqrt(dmu' (S + U U')^-1 dmu), S = diag(sigma0^2 for dc, sigmam^2 * scl otherwise).
s2 = sigmam^2 * Q.scl; s2(Q.isdc) = sigma0^2;
Di = 1 ./ s2; b = Di .* Q.dmu; DU = bsxfun(@times, Di, Q.U);
Kw = eye(size(Q.U, 2)) + Q.U.' * DU; ub = Q.U.' * b;
dp = sqrt(max(Q.dmu.' * b - ub.' * (Kw \ ub), 0));
end
