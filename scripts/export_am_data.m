% Literature AM data used in Figs. 6 and 7 (from data_lit/lit_data.m) -> work/am_data.json
D = lit_data(); E = struct('vm_fm', D.viemeister.fm, 'vm_thr', D.viemeister.thr, 'nb_fm', D.dau97a_nb.fm, 'nb_thr', D.dau97a_nb.thr, ...
    'nb_bw', D.dau97a_nb.bw, 'f9_fm', D.dau97a_fig9.fm, 'f9_mean', D.dau97a_fig9.mean);
fid = fopen(fullfile(ul_work(), 'am_data.json'), 'w'); fprintf(fid, '%s', jsonencode(E)); fclose(fid);
