"""Strict audit: zero-tolerance surface-rate test of archived admissibility claims."""
import sys, os, json, warnings
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', 'code')); sys.path.insert(0, os.path.join(H, '..', 'phase2_switching'))
warnings.filterwarnings('ignore')
import numpy as np
from exp_fv import Case
from fv_sched import FVS, grid, drawdown

fam = json.load(open(os.path.join(H, '..', 'phase2_switching', 'results', 'families.json')))
rate = json.load(open(os.path.join(H, '..', 'phase2_switching', 'results', 'rate.json')))
rw = json.load(open(os.path.join(H, '..', 'phase2_switching', 'results', 'rate_weak.json')))
out = dict(optimal=[], rate=[])

def strict(tt, ths, P, N):
    s = np.diff(ths) / np.diff(tt) / P
    lay = tt[1:] >= (5.0 / N) ** 2
    return float(np.min(s[lay])), float(np.min(s)), drawdown(ths[tt >= (5.0 / N) ** 2]), drawdown(ths)

for c in fam:
    C = Case(c['B1'], c['B2'], c['ts'])
    N = c['N'][1]
    tt, ths, Bv, tr = C.run('optimal', C.T, N)
    a, b, d1, d2 = strict(tt, ths, C.P, N)
    out['optimal'].append(dict(B1=c['B1'], B2=c['B2'], ts=c['ts'], N=N, min_rate_outside_layer=a,
                               min_rate_all=b, drawdown_outside=d1, drawdown_all=d2))
    print('opt', out['optimal'][-1], flush=True)

for x in rate + rw:
    C = Case(x['B1'], x['B2'], x['ts'])
    N = 3200 if x['case'] == 'weak' else 1600
    R = x['lam'] * C.D / C.T
    tau = grid(4 * C.T, 2 * N, 4 * C.T + 1.0)
    tt, ths, Bs, ta, te = FVS(N).run_rate_optimal(x['B1'], x['B2'], x['ts'], R, None, N // 2, None, tau=tau)
    a, b, d1, d2 = strict(tt, ths, C.P, N)
    out['rate'].append(dict(case=x['case'], B1=x['B1'], B2=x['B2'], ts=x['ts'], lam=x['lam'], N=N,
                            min_rate_outside_layer=a, min_rate_all=b, drawdown_outside=d1, drawdown_all=d2))
    print('rate', out['rate'][-1], flush=True)
json.dump(out, open(os.path.join(H, 'results', 'audit.json'), 'w'), indent=1)
