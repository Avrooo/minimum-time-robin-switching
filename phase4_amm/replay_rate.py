"""Task 1: replay the finite-amplitude ramp-then-hold candidate as a prescribed Robin schedule.

The archived candidate imposes theta_s = S on the hold arc as a Dirichlet condition (so a decrease
cannot be recorded there). Here the coefficient history B(tau) recorded from that run is replayed
through the Robin solver: (i) on the same grid, (ii) with the time levels doubled, (iii) with N doubled.
For every run we report the strict audit, the decrease of theta_s, the local rate of B against R,
and the deviation from the Dirichlet-hold run."""
import json, os, time
from multiprocessing import Pool
from common import *
from exp_fv import Case
from fv_sched import FVS, grid

P2 = os.path.join(W, 'phase2_switching', 'results')
rate = json.load(open(os.path.join(P2, 'rate.json'))) + json.load(open(os.path.join(P2, 'rate_weak.json')))


def refine(tau):
    m = 0.5 * (tau[1:] + tau[:-1]); t2 = np.empty(2 * len(tau) - 1); t2[0::2] = tau; t2[1::2] = m
    return t2


def one(x):
    t0 = time.time()
    C = Case(x['B1'], x['B2'], x['ts'])
    N = 3200 if x['case'] == 'weak' else 1600
    R = x['lam'] * C.D / C.T
    tau = grid(4 * C.T, 2 * N, 4 * C.T + 1.0)
    tt, thH, Bs, ta, te = FVS(N).run_rate_optimal(x['B1'], x['B2'], x['ts'], R, None, N // 2, None, tau=tau)
    Bf = lambda t: float(np.interp(t, tt, Bs))
    r = dict(case=x['case'], B1=x['B1'], B2=x['B2'], ts=x['ts'], lam=x['lam'], N=N, R=R, T_R=te, t_hold=ta,
             TR_over_Tstar=te / C.T, local_rate_over_R=local_rate(tt, Bs) / R,
             hold_dirichlet=strict_audit(tt, thH, C.P, N))
    for name, NN, tg in [('replay_same', N, tt), ('replay_dt2', N, refine(tt)), ('replay_N2', 2 * N, tt)]:
        if name == 'replay_N2' and N >= 3200:
            NN = N; tg = refine(refine(tt)); name = 'replay_dt4'
        t2, th2, B2v = FVS(NN).run_schedule(x['B1'], x['ts'], Bf, None, NN // 2, None, tau=tg)
        a = strict_audit(t2, th2, C.P, NN)
        a['max_dev_from_hold'] = float(np.max(np.abs(np.interp(tt, t2, th2) - thH)))
        a['decrease_post'] = drawdown(th2[t2 >= te]) if np.isfinite(te) else None
        r[name] = a
    r['cpu_s'] = time.time() - t0
    return r


if __name__ == '__main__':
    with Pool(2) as p:
        out = p.map(one, rate)
    json.dump(out, open(os.path.join(H, 'results', 'replay_rate.json'), 'w'), indent=1)
    for r in out:
        print(r['case'], r['lam'], '%.3f' % r['local_rate_over_R'], *['%s: dec %.1e/%.1e nneg %d dev %.1e' % (k, r[k]['decrease_outside'], r[k]['decrease_all'], r[k]['n_neg_outside'], r[k]['max_dev_from_hold']) for k in r if k.startswith('replay')])
