"""Derive every number quoted in the Abstract, Highlights and Conclusions from the archived result files.

Read-only: it opens the JSON archives of phase2/phase3/phase4 and writes key_numbers.json next to this script.
No simulation is run.  Usage:  python key_numbers.py
"""
import json, os
import numpy as np
from scipy.stats import beta

A = os.path.dirname(os.path.abspath(__file__))
W = os.path.abspath(os.path.join(A, '..', '..'))
R4 = os.path.join(W, 'phase4_amm', 'results')
R2 = os.path.join(W, 'phase2_switching', 'results')
J = lambda d, f: json.load(open(os.path.join(d, f)))

K = {}
fams = ['sqrt', 'exponential', 'cosine', 'linear']

# ---------------- PLA nominal, slew-rate-limited actuator
nom = J(R4, 'pla_nominal.json')
for r in nom:
    tag = 'PLA%dmm_R%g' % (round(r['L'] * 1e3), r['R'])
    for crit, key in (('strict', 'T_strict'), ('meas', 'T_measurable')):
        cand = r['near_optimal'][key]
        best = min(fams, key=lambda f: r[f][key])
        K[tag + '_' + crit] = dict(candidate=cand, best_standard=best, best_T=r[best][key],
                                   ratio=cand / r[best][key], reduction_pct=100 * (1 - cand / r[best][key]),
                                   linear=r['linear'][key])
    K[tag + '_Tstar_s'] = r['Tstar_s']

# ---------------- steel
st = J(R4, 'steel.json')
best = min(fams, key=lambda f: st[f]['T'])
c = st['near_optimal']['T']
K['steel'] = dict(Tstar_s=st['Tstar_s'], candidate=c, best_standard=best, best_T=st[best]['T'],
                  ratio=c / st[best]['T'], reduction_pct=100 * (1 - c / st[best]['T']),
                  rebound_inst=st['rebound_inst'], linear=st['linear']['T'], candidate_rebound=st['near_optimal']['rebound'])

# ---------------- ramp families: largest multiple of T* (finite amplitude, archived slope criterion)
fam = J(R2, 'families.json')
rat = [(c[f]['ratio'], f, c['B1'], c['B2'], c['ts']) for c in fam for f in fams]
K['family_max_ratio'] = max(rat)
K['family_min_ratio'] = min(rat)

# ---------------- LP benchmark
lp = J(R4, 'bench_lp.json')
K['lp'] = {k: dict(order=d['order'], gap_richardson_pct=100 * d['gap_richardson'],
                   finest_gap_pct=100 * d['rows'][-1]['gap'], finest_NK='%d/%d' % (d['rows'][-1]['N'], d['rows'][-1]['K']),
                   finest_fv_replay_decrease=d['rows'][-1]['fvs_decrease_all'])
           for k, d in lp.items() if 'order' in d}

# ---------------- NLP benchmark
nl = J(R4, 'bench_nlp.json')
K['nlp_extrap_gap_pct'] = {}
for k, d in nl.items():
    ms = d['meshes']
    ref = d['Tstar'] if k.endswith('norate') else d['T_R']
    g = [(m['T_best'] - ref) / ref for m in ms[-2:]]   # same two-level extrapolation as fill.py
    K['nlp_extrap_gap_pct'][k] = dict(finest=100 * g[1], extrapolated=100 * (2 * g[1] - g[0]),
                                      converged='%d/%d' % (ms[-1]['n_ok'], len(ms[-1]['runs'])))

# ---------------- robustness (fresh samples)
val = J(R4, 'pla_validation.json')
sched = ['near_optimal', 'near_optimal_nominal'] + fams
for mm, d in val.items():
    n = len(d['fresh'])
    out = {}
    for s in sched:
        reb = np.array([x[s]['rebound'] for x in d['fresh']], float)
        dur = np.array([x[s]['duration'] for x in d['fresh']], float)
        k = int((reb > 0.1).sum())
        ub = 1.0 if k == n else float(beta.ppf(0.95, k + 1, n - k))
        out[s] = dict(failures=k, n=n, rate_pct=100 * k / n, cp_upper_pct=100 * ub, max_rebound=float(reb.max()), median_duration=float(np.median(dur)))
    K['robust_' + mm] = out

json.dump(K, open(os.path.join(A, 'key_numbers.json'), 'w'), indent=1, default=float)
print(json.dumps(K, indent=1, default=float))
