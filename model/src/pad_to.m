function x = pad_to(x, k)
%PAD_TO  Zero-pad a row vector to a multiple of k samples.
x = [x, zeros(1, mod(-numel(x), k))];
end
