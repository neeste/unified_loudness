# Paper item -> script -> output (work/ unless noted)

| Item | Script | Output |
|---|---|---|
| Table II, Table S3 (CLS per condition, Leibold) | scripts/loudness/dn_run.m (mode 'inst', 'avg'), scripts/loudness/nea_run.m, scripts/table_cls.py | dn_inst.json, dn_avg.json, nea.json, table_cls.md |
| Fig. 2, Fig. 3 | same, then scripts/figures/make_plt_figs.py | fig2_cls.plt, fig3_mbld.plt |
| Sec. IV A 3, Fig. 4 (loudness and duration) | scripts/loudness/loudness_duration.m | fig/fig4_duration.json, fig4_duration.plt |
| Sec. IV B, Fig. 5, Table S4 rows 1 and 2 | scripts/id/id_prof_ps2.m, scripts/id/fit_ps3.py | id/ps_frozen.mat, id/ps_frozen.json, fig5_id.plt |
| Sec. IV B 4 (thresholds in quiet) | scripts/id/thr_ps.m, scripts/id/thr_ps.py | id/thr_ps.json |
| Sec. IV C 1 and 2, Figs. 6 and 7, Table S5 | scripts/am/cache_part.m (vset_none), scripts/am/am_fit_frozen.m, scripts/export_am_data.m | cache/*.mat, fitFROZEN_v1.json, am_data.json, fig6_am_train.plt, fig7_am_heldout.plt |
| Sec. IV C 3 (AM after DN) | scripts/am/vset_dngf.m, scripts/am/cache_part.m (vset_dngf), scripts/am/fit_eval_dng2.m (pp frozen); see scripts/run_parallel.sh, jobs A2 and B3 | cache_dngf/*.mat, fitDNGF_*.json |
| Fig. 1 | scripts/figures/make_plt_fig1.py | fig1_model.plt |
| Table S4 other rows, Table S5 variants (S5) | scripts/id/id_spont.py (kinds sat2, dng1, dngs, dngs3f, lfix, lfree), scripts/id/thr_spont.py, scripts/am/fit_eval_dng2.m, scripts/am/fit_eval_looks.m, scripts/loudness/dng_run.m, dng_run5.m | see the script headers |
Variant scripts that need the window-mean profiles use scripts/id/id_profiles.m and id_profiles4.m first; the
adaptation variants use scripts/am/ad_variants.m with cache_part.m (no vset).

| Table S2 bootstrap CIs (ID, AM) | scripts/id/id_prof_ps2.m (frozen A_sat, w profile), scripts/bootstrap/boot_id.py, scripts/bootstrap/boot_am.py | bootstrap/id_boot.json, bootstrap/am_boot.json (copies in results/bootstrap/) |

## Model of record (Drafts 7 and 8, 2026-12-04): scripts/model_of_record/

| Item | Script | Output |
|---|---|---|
| Intensity discrimination, two fiber groups without normalization (Sec. IV B, Fig. 5) | draft7/scripts/id_prof_nodn.m, draft7/scripts/fit_nodn.py, draft7/scripts/nodn_to_ps.py | draft7/results/ |
| Thresholds in quiet | draft7/scripts/thr_nodn.py | draft7/results/ |
| AM fit on the model of record (Sec. IV C) | draft7/scripts/s2_nodn.m, draft7/scripts/am_fit_s2.m | draft7/results/ |
| NEA on the time-averaged rate (Table III) | draft7/scripts/nea_cache_avg.m, draft7/scripts/nea_run_avg.m | draft7/results/ |
| Per-sample read-out with r fixed at 0.1; r checks (r = 0, 0.05, free) | draft8/scripts/id_prof_nodn.m, fit_nodn.py, rfit.py, r05.py, single.py, hp_info.py, thr_nodn.py | draft8/results/*.json |
| AM looks and held-out tests (Sec. IV C, Sec. V C) | draft8/scripts/am_fit_s2.m, am_looks_nodn.m, s2_nodn.m, amq.sh | draft8/results/*.json |
| Fig. 8 (mechanism) | draft8/make_fig8.py from draft8/mech.json | draft8/fig8_mechanism.plt |
