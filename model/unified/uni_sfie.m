function y = uni_sfie(x, te, ti, nd, A, S, fs)
%UNI_SFIE  Same-frequency inhibition-excitation rate stage (after Nelson and Carney 2004):
%   y = max(A * (alpha_te * x) - S * delay_nd(alpha_ti * x), 0), alpha = unit-area alpha function.
ae = exp(-1 / (te * fs)); ai = exp(-1 / (ti * fs));
ex = filter((1 - ae)^2, conv([1, -ae], [1, -ae]), x, [], 2);
ih = filter((1 - ai)^2, conv([1, -ai], [1, -ai]), x, [], 2);
ih = [zeros(size(x, 1), nd), ih(:, 1:end-nd)];
y = max(A * ex - S * ih, 0);
end
