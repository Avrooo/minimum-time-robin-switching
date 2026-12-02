"""Robust (conservative) durations of the conventional ramps under the same uncertainty samples as pla.py.

For every Monte Carlo sample (same seed and draw order as pla.monte_carlo) and each family
(linear, exponential, cosine) find the shortest duration T whose rate-limited schedule
max(h1 - (h1-h2) g(t/T), h1 - R t, h2) keeps the rebound <= 0.1 K. The conservative open-loop
duration of a family is the maximum over samples. Also re-verifies the conservative near-optimal
schedule (nominal candidate stretched by the largest per-sample factor) on every sample.
"""
import os, sys, json, time
from multiprocessing import Pool
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import numpy as np
import pla
from pla import NOM, RH, DTH, run_phys, rebound, shape_sched, rate_candidate


def samples(n=200, seed=7):
    rng = np.random.default_rng(seed); out = []
    for i in range(n):
        p = dict(NOM)
        p['k'] = rng.uniform(0.11, 0.21)
        rc = NOM['rho'] * NOM['cp'] * rng.uniform(0.9, 1.1); p['cp'] = rc / p['rho']
        p['h1'] = NOM['h1'] * rng.uniform(0.8, 1.2); p['h2'] = NOM['h2'] * rng.uniform(0.75, 1.25)
        out.append(p)
    return out


def tmin(p, L, fam, lo, hi):
    def ok(T):
        t, Ts = run_phys(p, L, shape_sched(p, fam, T, RH), max(4 * T, T + 600.0))
        return rebound(t, Ts) <= DTH
    while not ok(hi):
        hi *= 1.4
    while ok(lo) and lo > 1.0:
        lo /= 1.4
    for _ in range(12):
        m = np.sqrt(lo * hi)
        if ok(m):
            hi = m
        else:
            lo = m
        if hi / lo < 1.003:
            break
    return hi


def work(args):
    L, i, p, nomT, hRinfo = args
    r = dict(i=i)
    for fam in ['linear', 'exponential', 'cosine']:
        r[fam] = tmin(p, L, fam, 0.6 * nomT[fam], 1.3 * nomT[fam])
    return r


if __name__ == '__main__':
    t0 = time.time()
    d = json.load(open(os.path.join(H, 'results', 'pla.json')))
    out = {}
    for L, key in [(5e-3, '5mm'), (10e-3, '10mm')]:
        fams = d[key]['families']['R=%g' % RH]
        nomT = {f: fams[f]['T_measurable'] for f in ['linear', 'exponential', 'cosine']}
        S = samples()
        with Pool(2) as pool:
            rows = pool.map(work, [(L, i, p, nomT, None) for i, p in enumerate(S)])
        # verify conservative near-optimal and conservative families on every sample
        hR, TR, _ = rate_candidate(dict(NOM), L, RH)
        smax = max(r['stretch_needed'] for r in d[key]['mc'])
        ver = []
        for p in S:
            f = lambda t, p=p: p['h2'] + (hR(t / smax) - NOM['h2']) * (p['h1'] - p['h2']) / (NOM['h1'] - NOM['h2'])
            t, T = run_phys(p, L, f, 3 * TR * smax + 600)
            ver.append(rebound(t, T))
        cons = {f: max(r[f] for r in rows) for f in ['linear', 'exponential', 'cosine']}
        ver_f = {}
        for fam in cons:
            vv = []
            for p in S:
                t, T = run_phys(p, L, shape_sched(p, fam, cons[fam], RH), max(4 * cons[fam], cons[fam] + 600))
                vv.append(rebound(t, T))
            ver_f[fam] = max(vv)
        out[key] = dict(rows=rows, conservative=cons, near_opt_stretch=smax, near_opt_conservative_T=smax * TR,
                        verify_near_opt_max_rebound=max(ver), verify_family_max_rebound=ver_f)
        print(key, cons, smax * TR, max(ver), ver_f, '%.0fs' % (time.time() - t0), flush=True)
        json.dump(out, open(os.path.join(H, 'results', 'pla_mc2.json'), 'w'), default=float)
