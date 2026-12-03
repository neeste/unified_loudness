function [Pv, lab] = ad_variants(P0)
%AD_VARIANTS  Adaptation stages placed between Eq. 1 and the per-CF channels (both the loudness
%   channel and the modulation channels see the adapted rate), default Version 8 front end.
B = P0; B.mod_cfs = [4 8 16 32 64 128 256]; B.env_lp = 300; B.mod_hp_ratio = 0.5; B.seg_s = 0.05;
L = {{'ad_type','none'}, ...
     {'ad_type','ff','ad_g',1,'ad_tau',0.05}, {'ad_type','ff','ad_g',1,'ad_tau',0.2}, ...
     {'ad_type','diff','ad_vnorm',80,'ad_ss',0}, {'ad_type','diff','ad_vnorm',20,'ad_ss',1}};
Pv = {}; lab = {};
for i = 1:numel(L)
    C = B; f = L{i}; for k = 1:2:numel(f), C.(f{k}) = f{k+1}; end
    Pv{end+1} = C; lab{end+1} = strjoin(cellfun(@num2str, f(2:2:end), 'UniformOutput', false), '_'); %#ok<AGROW>
end
end
