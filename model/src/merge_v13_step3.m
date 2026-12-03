function merge_v13_step3(here, nv, pre)
if nargin < 3, pre = 'v13'; end
%MERGE_V11_STEP3  Combine the three step-3 parts (rates 1-3, 4-6, 7-9) of run_v13_cache.
for v = 1:nv
    St = {};
    for k = 1:3
        C = load(fullfile(here, 'results', sprintf([pre '_%d_cache_step3_%d.mat'], v, k)));
        St = [St; C.St]; Sref = C.Sref; mdb = C.mdb; %#ok<AGROW>
    end
    save('-v7', fullfile(here, 'results', sprintf([pre '_%d_cache_step3.mat'], v)), 'Sref', 'St', 'mdb');
end
end
