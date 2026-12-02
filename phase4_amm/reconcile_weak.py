"""Complete reconcile.json: for the two weak cases (abrupt-switch depression comparable to DELTA_THETA) only the
decrease at the archived duration is evaluated; bisection under the absolute tolerance is not meaningful there."""
import json, os
from common import *
from reconcile import fam, FAMS, dec
from exp_fv import Case
rows = json.load(open(os.path.join(H, 'results', 'reconcile_partial.json')))
dep = json.load(open(os.path.join(W, 'phase2_switching', 'results', 'families.json')))
out = []
for r in rows:
    c = fam[r['case']]; r['weak'] = c['lam_w'] < 0.05
    r['inst_depression'] = c['depression_at_Tstar']['instant'] if 'instant' in c.get('depression_at_Tstar', {}) else None
    if r['weak']:
        r['T_decrease'] = None; r['ratio_decrease_over_slope'] = None
    out.append(r)
for ci in range(len(fam)):
    if any(r['case'] == ci for r in out):
        continue
    c = fam[ci]; C = Case(c['B1'], c['B2'], c['ts']); N = c['N'][1]
    for f in FAMS:
        T = c[f]['T_fine']; d_out, d_all = dec(C, f, T, N)
        out.append(dict(case=ci, B1=c['B1'], B2=c['B2'], ts=c['ts'], N=N, family=f, T_slope=T, dec_at_T_slope_outside=d_out, dec_at_T_slope_all=d_all,
                        T_decrease=None, ratio_decrease_over_slope=None, Tstar=C.T, weak=c['lam_w'] < 0.05,
                        inst_depression=c['depression_at_Tstar'].get('instant') if isinstance(c.get('depression_at_Tstar'), dict) else None))
        print(out[-1], flush=True)
json.dump(out, open(os.path.join(H, 'results', 'reconcile.json'), 'w'), indent=1, default=float)
