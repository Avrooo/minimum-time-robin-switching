"""Steel example re-run with the corrected actuator model (slew-rate limiter, R = 1000 W m^-2 K^-1 s^-1)
and local-rate verification; same physical data as the earlier demonstration.
"""
import json, os
from common import *
from pla import exact, run_phys, rebound
import pla_amm as A

P = dict(k=30.0, rho=7800.0, cp=600.0, T0=850.0, Tinf=30.0, h1=3000.0, h2=100.0, t_s=3.0)
L = 0.01
R = 1000.0
STRICT_K = DELTA_THETA * abs(P['T0'] - P['Tinf'])        # 3.7e-3 K, same dimensionless tolerance as elsewhere


def cand_phys(R):
    from fv_sched import FVS, grid
    from scipy.interpolate import PchipInterpolator
    tsc, B1, B2, ts = A.scales(P, L); Rd = R * L / P['k'] * tsc; T0 = exact(P, L)['T']
    tau = grid(6 * T0 + (B1 - B2) / Rd, 1600, 6 * T0 + (B1 - B2) / Rd + 0.5)
    tt, ths, Bs, ta, te = FVS(800).run_rate_optimal(B1, B2, ts, Rd, None, 400, None, tau=tau)
    ip = PchipInterpolator(tt * tsc, Bs * P['k'] / L); end = te * tsc
    return (lambda t: np.maximum(ip(np.clip(np.asarray(t, float), 0, end)), P['h2'])), end, ta * tsc


if __name__ == '__main__':
    ex = exact(P, L); Ts = ex['Tstar_s']
    out = dict(Tstar_s=Ts, rebound_inst=ex['rebound_inst'], tinst_s=ex['tinst_s'], tc_s=ex['tc_s'], R=R, strict_K=STRICT_K)
    hR, TR, ta = cand_phys(R)
    e = A.evaluate(P, L, hR, R, TR)
    out['near_optimal'] = dict(T=e['duration'], rebound=e['rebound'], local_rate_over_R=e['local_rate_over_R'], t_hold_s=ta)
    print('cand', out['near_optimal'], flush=True)
    for fam in A.FAMS:
        mk = lambda T, fam=fam: A.fam_cmd(P, fam, T)
        T = A.tmin(P, L, mk, R, 0.5 * Ts, 4 * Ts, STRICT_K)
        e = A.evaluate(P, L, mk(T), R, T)
        out[fam] = dict(Tnom=T, T=e['duration'], rebound=e['rebound'], local_rate_over_R=e['local_rate_over_R'])
        print(fam, out[fam], flush=True)
    # histories for the figure
    hist = {}
    for name, cmd, Tn in [('instant', lambda t: P['h2'] + 0 * np.asarray(t, float), 1.0), ('near_optimal', hR, TR),
                          ('linear_at_TR', A.fam_cmd(P, 'linear', TR), TR), ('linear_min', A.fam_cmd(P, 'linear', out['linear']['Tnom']), out['linear']['Tnom'])]:
        t_end = max(3 * Ts, 1.3 * out['linear']['T'])
        S = A.Sched(cmd, R, t_end); t, T = run_phys(P, L, S, t_end, N=800)
        j = np.unique(np.linspace(0, len(t) - 1, 700).astype(int))
        hist[name] = dict(t=t[j].tolist(), T=T[j].tolist(), h=[S(x) for x in t[j]], rebound=rebound(t, T))
    out['hist'] = hist
    json.dump(out, open(os.path.join(H, 'results', 'steel.json'), 'w'), default=float)
