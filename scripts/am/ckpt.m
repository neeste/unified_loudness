function R = ckpt(part, i, fn)
%CKPT  Row checkpoint: load /tmp/work/cache/ck/<part>_<i>.mat if present, else compute fn() and save.
cd_ = evalin('base', 'cdir', 'fullfile(ul_work(), ''cache'')'); if ~exist([cd_ '/ck'], 'dir'), mkdir([cd_ '/ck']); end
f = sprintf('%s/ck/%s_%d.mat', cd_, part, i);
if exist(f, 'file'), L = load(f); R = L.R; return; end
R = fn(); save('-v7', f, 'R');
end
