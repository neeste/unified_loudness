function [Pv, lab] = v17_variants(P0)
%V17_VARIANTS  Steeper low-frequency skirt on the 4-Hz channel only (Version 8 default front end:
%   channels 4 to 256 Hz, 300-Hz envelope lowpass, other channels highpass at fm/2, first order).
B = P0; B.mod_cfs = [4 8 16 32 64 128 256]; B.env_lp = 300; Pv = {}; lab = {};
for c = {[0.75 2], [1 2], [1 4]}
    C = B; C.mod_hp_ratio = [c{1}(1), 0.5 * ones(1, 6)]; C.mod_hp_order = [c{1}(2), ones(1, 6)];
    Pv{end+1} = C; lab{end+1} = sprintf('ch4_hp%.2f_order%d', c{1}(1), c{1}(2)); %#ok<AGROW>
end
end
