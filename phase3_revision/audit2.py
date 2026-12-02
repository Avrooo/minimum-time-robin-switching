import sys, os, json, warnings
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', 'code')); sys.path.insert(0, os.path.join(H, '..', 'phase2_switching'))
warnings.filterwarnings('ignore')
import numpy as np
from exp_fv import Case
fam = json.load(open(os.path.join(H, '..', 'phase2_switching', 'results', 'families.json')))
a = json.load(open(os.path.join(H, 'results', 'audit.json')))
for i, c in enumerate(fam):
    C = Case(c['B1'], c['B2'], c['ts']); N = c['N'][1]
    tt, ths, Bv, tr = C.run('optimal', C.T, N)
    lay = tt >= (5.0 / N) ** 2
    hold = lay & (tt <= C.T); post = tt >= C.T
    d_hold = float(np.max(np.abs(ths[hold] - ths[0])))
    run = np.maximum.accumulate(ths[post]); d_post = float(np.max(run - ths[post]))
    s = np.diff(ths[post]) / np.diff(tt[post]) / C.P
    a['optimal'][i].update(hold_drift=d_hold, post_drawdown=d_post, post_min_rate=float(s.min()))
    print(c['B1'], c['B2'], c['ts'], 'hold drift %.2e post drawdown %.2e post min rate %.2e' % (d_hold, d_post, s.min()), flush=True)
json.dump(a, open(os.path.join(H, 'results', 'audit.json'), 'w'), indent=1)
