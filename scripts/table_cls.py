"""Table II / S3: CLS RMS error per condition and Leibold zero-refit error, from work/dn_inst.json, work/dn_avg.json
and work/nea.json. Writes work/table_cls.md."""
import os, json, numpy as np
WORK = os.environ.get('UL_WORK', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work'))
K = ['BT_qoct', 'BT_1oct', 'UW_20Hz', 'UW_100Hz', 'UW_qoct', 'UW_1oct']
f = lambda a: np.array([[np.nan if v is None else v for v in r] for r in a], float)
T = json.load(open(os.path.join(WORK, 'dn_inst.json')))['targets']; rows = []
for lab, fn in [('DN on time-averaged rate', 'dn_avg.json'), ('DN per sample (frozen)', 'dn_inst.json'), ('NEA', 'nea.json')]:
    J = json.load(open(os.path.join(WORK, fn))); r = J['runs'][0]; P = r['pred']
    e = [float(np.sqrt(np.nanmean((f(P[k]) - f(T[k])) ** 2))) for k in K]
    lb = float(np.sqrt(np.mean((np.array(r['leib']) - np.array(J['leib_data'])) ** 2)))
    rows.append('| %s | %s | %.2f | %.2f |' % (lab, ' | '.join('%.2f' % v for v in e), r['rmse'], lb))
out = '| Model | ' + ' | '.join(K) + ' | all | Leibold zero refit |\n|' + '---|' * 9 + '\n' + '\n'.join(rows) + '\n'
open(os.path.join(WORK, 'table_cls.md'), 'w').write(out); print(out)
