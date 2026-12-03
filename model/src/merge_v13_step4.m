function merge_v13_step4(here, nv, pre)
if nargin < 3, pre = 'v13'; end
%MERGE_V11_STEP4  Combine the per-band step-4 caches of run_v13_cache into the run_v6_fit format.
for v = 1:nv
    Sref = cell(1, 3); St = [];
    for ib = 1:3
        C = load(fullfile(here, 'results', sprintf([pre '_%d_cache_step4_%d.mat'], v, ib)));
        Sref{ib} = C.Sref;
        if isempty(St), St = cell(3, size(C.St, 1), size(C.St, 2)); end
        St(ib, :, :) = reshape(C.St, [1 size(C.St)]);
        mdb = C.mdb;
    end
    save('-v7', fullfile(here, 'results', sprintf([pre '_%d_cache_step4.mat'], v)), 'Sref', 'St', 'mdb');
end
end
