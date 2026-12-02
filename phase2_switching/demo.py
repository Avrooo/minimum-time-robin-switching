"""Phase 4 engineering demonstration (model computations, not experiments)."""
import sys, os, json, warnings
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
warnings.filterwarnings('ignore')
import numpy as np
from exp_fv import Case
from fv_sched import FVS, grid, drawdown
from optimal import SHAPES, f_rate

cases = {
 'PLA slab, fan shut-down (manuscript Scenario B)': dict(l=4e-3, k=0.2, rho=1200, c=1800, h1=500, h2=5, ts_s=10.0,
        T0=25.0, Tinf=100.0, Rh=50.0),
 'Steel plate, water-to-air transition (re-reddening)': dict(l=10e-3, k=30.0, rho=7800, c=600, h1=3000, h2=100,
        ts_s=3.0, T0=850.0, Tinf=30.0, Rh=1000.0),
}
out = {}
for name, p in cases.items():
    alpha = p['k'] / (p['rho'] * p['c']); tsc = p['l'] ** 2 / alpha
    B1, B2, ts = p['h1'] * p['l'] / p['k'], p['h2'] * p['l'] / p['k'], p['ts_s'] / tsc
    C = Case(B1, B2, ts)
    dT = p['Tinf'] - p['T0']
    tt, ths, Bv, tr = C.run('instant', C.T, 1600)
    dip = drawdown(ths[tt >= tr]) * abs(dT)
    res = dict(B1=B1, B2=B2, ts=ts, time_scale_s=tsc, Tstar_s=C.T * tsc, tau_inst_s=C.tinst * tsc,
               tc_inst_s=C.tc * tsc, instant_reversal_K=dip, T_weak_s=C.H.weak(B2)['T_weak'] * tsc)
    for fam in ['linear', 'exponential', 'cosine', 'sqrt', 'optimal']:
        a = C.Tmin(fam, 800, C.T * 1.5); b = C.Tmin(fam, 1600, a)
        res[fam + '_min_s'] = (4 * b - a) / 3 * tsc
    # actuator rate limit: dh/dt >= -Rh  ->  dB/dtau >= -R
    R = p['Rh'] * p['l'] / p['k'] * tsc
    lam = R * C.T / C.D
    N = 1600
    tau = grid(4 * C.T, 2 * N, 4 * C.T + 1.0)
    t2, th2, Bs, ta, te = FVS(N).run_rate_optimal(B1, B2, ts, R, None, N // 2, None, tau=tau)
    res.update(Rh=p['Rh'], lam=lam, rate_opt_s=te * tsc, rate_opt_reversal_K=drawdown(th2[t2 >= (5 / N) ** 2]) * abs(dT),
               linear_at_max_rate_s=C.D / R * tsc, f_weak=f_rate(lam))
    # is the linear ramp at the maximum rate admissible?
    s = C.mslope('linear', C.D / R, 1600)
    res['linear_at_max_rate_admissible'] = bool(s >= 0)
    # schedules for the figure
    tq = np.linspace(0, 1.2 * max(res['linear_min_s'], te * tsc) / tsc, 400)
    res['curve_tau_s'] = (tq * tsc).tolist()
    res['curve_h_opt'] = [C.sched('optimal', C.T)(t) * p['k'] / p['l'] for t in tq]
    res['curve_h_rate'] = np.interp(tq, t2, Bs).tolist()
    res['curve_h_rate'] = [b * p['k'] / p['l'] for b in res['curve_h_rate']]
    T_lin = res['linear_min_s'] / tsc
    res['curve_h_lin'] = [C.sched('linear', T_lin)(t) * p['k'] / p['l'] for t in tq]
    # surface temperature histories (deg C) for instant, linear at T*, optimal
    hist = {}
    for fam, T in [('instant', C.T), ('linear', C.T), ('optimal', C.T), ('linear_min', T_lin)]:
        f = 'linear' if fam.startswith('linear') else fam
        tt, ths, Bv, tr = C.run(f, T, 1600)
        m = tt <= 1.2 * max(T_lin, te)
        hist[fam] = dict(t_s=(tt[m] * tsc).tolist(), T=(p['T0'] + ths[m] * dT).tolist())
    m = t2 <= 1.2 * max(T_lin, te)
    hist['rate_opt'] = dict(t_s=(t2[m] * tsc).tolist(), T=(p['T0'] + th2[m] * dT).tolist())
    res['hist'] = hist
    out[name] = res
    print(name, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items() if not k.startswith(('curve', 'hist'))}, flush=True)
json.dump(out, open('results/demo.json', 'w'), default=float)
