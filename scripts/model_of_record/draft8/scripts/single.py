import sys, json; sys.path.insert(0, '/tmp/repro/scripts/id'); import fit_nodn as F
out = {}
for lab, kw in (('both', dict(w=0.005)), ('highSR_only', dict(w=0.0)), ('lowSR_only', dict(w=0.005, g1=0.0))):
    for mode in ('ps',):
        d = F.fit(1.0083, 0.1, mode, **kw); out[lab] = d; print(lab, F.line(d))
json.dump(out, open('/mnt/project-files/adaptation-test/draft8/single_group.json', 'w'), indent=1)
