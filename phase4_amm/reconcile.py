"""Task 1: reconcile the two numerical reversal criteria used in the archive.

Archived family durations (Section 7.4) were bisected with a slope criterion (minimum discrete surface
rate >= -1e-5 P outside the start-up layer). The PLA/steel/benchmark results use the cumulative-decrease
criterion (decrease of theta_s <= DELTA_THETA = 4.5e-6). For every archived (case, family) this script
(i) evaluates the cumulative decrease at the archived fine-mesh duration and (ii) re-bisects the minimum
duration under the decrease criterion on the same mesh, so the two can be compared directly.
"""
import json, os, time
from multiprocessing import Pool
from common import *
from exp_fv import Case

fam = json.load(open(os.path.join(W, 'phase2_switching', 'results', 'families.json')))
FAMS = ['optimal', 'sqrt', 'linear', 'exponential', 'cosine']


def dec(C, f, T, N):
    tt, ths, Bv, tr = C.run(f, T, N)
    return drawdown(ths[tt >= (LAYER / N) ** 2]), drawdown(ths)


def one(args):
    ci, f = args
    c = fam[ci]; C = Case(c['B1'], c['B2'], c['ts']); N = c['N'][1]
    t0 = time.time()
    T_slope = c[f]['T_fine'] if f != 'optimal' else c[f].get('T_fine', C.T)
    d_out, d_all = dec(C, f, T_slope, N)
    ok = lambda T: dec(C, f, T, N)[1] <= DELTA_THETA
    hi = T_slope; lo = T_slope
    while not ok(hi):
        hi *= 1.05
    lo = hi / 1.05
    while ok(lo):
        lo /= 1.05
    for _ in range(14):
        m = np.sqrt(lo * hi)
        if ok(m):
            hi = m
        else:
            lo = m
        if hi / lo < 1 + 2e-4:
            break
    r = dict(case=ci, B1=c['B1'], B2=c['B2'], ts=c['ts'], N=N, family=f, T_slope=T_slope, dec_at_T_slope_outside=d_out,
             dec_at_T_slope_all=d_all, T_decrease=hi, ratio_decrease_over_slope=hi / T_slope, Tstar=C.T, cpu_s=time.time() - t0)
    print(r, flush=True)
    return r


if __name__ == '__main__':
    jobs = [(i, f) for i in range(len(fam)) for f in FAMS]
    with Pool(2) as p:
        out = p.map(one, jobs)
    json.dump(out, open(os.path.join(H, 'results', 'reconcile.json'), 'w'), indent=1, default=float)
