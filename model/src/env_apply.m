function y = env_apply(c, n, a)
%ENV_APPLY  Multiply the first n samples of c by envelope a (clipped at 0).
y = c; y(1:n) = c(1:n) .* max(a, 0);
end
