"""A: exact T* (two routes), asymptotics, T*/tau*_inst over regimes and maps."""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "code"))
import json, os, sys, warnings
import numpy as np
warnings.filterwarnings('ignore')
from optimal import Hold, c_shape, SHAPES, f_rate
from switchrobin import Problem
OUT = os.path.join(os.path.dirname(__file__), 'results'); os.makedirs(OUT, exist_ok=True)
B1S, TSS = [0.5, 2.0, 10.0], [0.02, 0.1, 0.5]

def fit(x, y):
    x, y = np.asarray(x), np.abs(np.asarray(y)); m = y > 0
    return float(np.polyfit(np.log(x[m]), np.log(y[m]), 1)[0])

rows, summ = [], []
for B1 in B1S:
    for ts in TSS:
        H = Hold(B1, ts)
        fr = np.logspace(-6, -0.0044, 31)
        R = []
        for r in fr:
            B2 = B1 * (1 - r)
            TV = H.Tstar(B2, 'V'); TS = H.Tstar(B2, 'S') if TV > 3e-3 else np.nan
            pr = Problem(B1, B2, ts); ti = pr.tau_star(); tc = pr.tau_c(ti)
            w = H.weak(B2)
            d = dict(B1=B1, ts=ts, B2=B2, frac=float(r), T=TV, T_S=TS, eps=w['eps'], T_weak=w['T_weak'],
                     lam_w=w['eps'] * (B1 + ts ** -0.5), tau_inst=ti, tc_inst=tc, T_neu=H.neumann(B2))
            R.append(d)
        rows += R
        lam = np.array([d['lam_w'] for d in R]); e = np.array([d['eps'] for d in R])
        T = np.array([d['T'] for d in R]); Tw = np.array([d['T_weak'] for d in R])
        rat = T / np.array([d['tau_inst'] for d in R])
        win = (lam >= 1e-4) & (lam <= 1e-2)
        # Neumann sweep
        b2s = np.logspace(-7, -1, 13) * B1
        nrows = []
        for b2 in b2s:
            Tn = H.Tstar(b2, 'S'); nrows.append(dict(B1=B1, ts=ts, B2=float(b2), T=Tn, T_neu=H.neumann(b2)))
        en = np.array([abs(d['T'] - d['T_neu']) for d in nrows])
        rows += nrows
        relS = [abs(d['T_S'] / d['T'] - 1) for d in R if np.isfinite(d['T_S'])]
        summ.append(dict(B1=B1, ts=ts, p_weak=fit(e[win], T[win] / Tw[win] - 1),
                         ratio_at_lam1e3=float(np.interp(np.log(1e-3), np.log(lam), rat)),
                         max_routes=float(max(relS)), min_ratio=float(rat.min()), max_ratio=float(rat.max()),
                         neu_err_1e4=float(en[np.argmin(abs(b2s / B1 - 1e-4))]),
                         neu_monotone=bool(np.all(np.diff(en[: np.argmin(abs(b2s / B1 - 1e-2)) + 1]) > 0)),
                         D0=H.D0, U0=H.U0, P=H.P))
        print(summ[-1], flush=True)
consts = {n: c_shape(n) for n in SHAPES}
lam = np.logspace(-1.5, 2, 60)
json.dump(dict(rows=rows, summary=summ, c_shapes=consts,
               f_rate=dict(lam=lam.tolist(), f=[f_rate(l) for l in lam])),
          open(os.path.join(OUT, 'exact.json'), 'w'), default=float)
print('c_shapes', consts)
