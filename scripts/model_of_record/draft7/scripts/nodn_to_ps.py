"""Convert nodn_{h,f,v}.mat to the ps_*.mat layout (Y1, Y2, Y1w, Y2w, A) for given Asat, w, r, so that
fit_ps3.py and boot_id.py run unchanged on the model without Eq. 6. Usage: nodn_to_ps.py Asat w r out.mat"""
import os, sys, numpy as np, scipy.io as sio
WORK = os.environ.get('UL_WORK', '/tmp/work'); asat, w, r = map(float, sys.argv[1:4])
L = lambda p: sio.loadmat(os.path.join(WORK, 'id', 'nodn_%s.mat' % p), squeeze_me=True, struct_as_record=False)['R']
RH, RF, RV = L('h'), L('f'), L('v'); AS = list(np.atleast_1d(RH.AS)); RR = list(np.atleast_1d(RH.RR))
ia, ir = AS.index(asat), RR.index(r)
def cv(O):
    P = np.asarray(O.P, float); X = np.asarray(O.X, float)
    if P.ndim == 3: P = P[..., None]; X = X[:, :, :, None]
    A = P + r
    return dict(A=P, Y1=X[..., ia, ir], Y2=w*A, Y1w=A/(1+A/asat), Y2w=w*A)
R = dict(h=RH.h, HL=RH.HL, ht=cv(RH.ht), hn=cv(RH.hn), fl_dur=RF.fl_dur, fl_L=RF.fl_L,
         fl=np.array([cv(o) for o in np.atleast_1d(RF.fl)], dtype=object),
         vm_L=RV.vm_L, vm_q=cv(RV.vm_q), vm_hp=cv(RV.vm_hp), vm_lp=cv(RV.vm_lp), G=dict(r=r, Asat=asat, w=w, dn=0))
sio.savemat(sys.argv[4], {'R': R})
