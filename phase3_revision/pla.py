"""Pre-experimental PLA specimen study (model predictions under stated assumptions; not experiments).

Assumptions (stated in the manuscript):
  80 x 80 mm PLA plate of thickness L = 5 or 10 mm, fan-cooled on the top face, bottom face on an
  insulating support (one-sided 1-D slab, l = L); edge losses neglected (1-D centre-line model).
  Nominal k = 0.15 W/mK, rho = 1240 kg/m3, cp = 1800 J/kgK; T0 = 45 C, Tinf = 23 C;
  h1 = 45, h2 = 8 W/m2K; transition starts after 60 s of forced cooling.
  Actuator: dh/dt >= -R_h with nominal R_h = 2 W/m2K per s.
  Uncertainty box: k 0.11-0.21, rho*cp +-10 %, h1 +-20 %, h2 +-25 % (uniform, independent).
  Measurable reversal threshold: 0.1 K.
"""
import sys, os, json, time, warnings
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', 'code')); sys.path.insert(0, os.path.join(H, '..', 'phase2_switching'))
warnings.filterwarnings('ignore')
import numpy as np
from scipy.interpolate import PchipInterpolator
from switchrobin import Problem
from optimal import Hold, SHAPES
from fv_sched import FVS, grid, drawdown

NOM = dict(k=0.15, rho=1240.0, cp=1800.0, T0=45.0, Tinf=23.0, h1=45.0, h2=8.0, t_s=60.0)
RH = 2.0
DTH = 0.1
STRICT = 1e-4
RSLOW = 0.1
NFV = 400


def scales(p, L):
    alpha = p['k'] / (p['rho'] * p['cp'])
    tsc = L * L / alpha
    return tsc, p['h1'] * L / p['k'], p['h2'] * L / p['k'], p['t_s'] / tsc


def run_phys(p, L, hfun, t_end, N=NFV, K=None):
    """Run FV for a physical schedule h(t_after_switch). Returns t (s), surface T (C)."""
    tsc, B1, B2, ts = scales(p, L)
    K = K or 3 * N
    tau = np.concatenate([np.linspace(0, 1, K + 1) ** 2 * (t_end / tsc)])
    fv = FVS(N)
    tt, ths, Bv = fv.run_schedule(B1, ts, lambda t: hfun(t * tsc) * L / p['k'], None, N // 2, None, tau=tau)
    return tt * tsc, p['T0'] + ths * (p['Tinf'] - p['T0'])


def rebound(t, T, layer=0):
    """maximum rise of the surface temperature above its running minimum, measured from the
    pre-switch value (so the instantaneous jump of an abrupt switch is included), K."""
    T = np.asarray(T)[layer:]
    run = np.minimum.accumulate(T)
    return float(np.max(T - run))


def exact(p, L):
    tsc, B1, B2, ts = scales(p, L)
    Hh = Hold(B1, ts); T = Hh.Tstar(B2)
    pr = Problem(B1, B2, ts); ti = pr.tau_star(); tc = pr.tau_c(ti)
    dip = -pr.dtheta(ti) * abs(p['Tinf'] - p['T0'])
    return dict(tsc=tsc, B1=B1, B2=B2, ts=ts, Tstar_s=T * tsc, tinst_s=ti * tsc, tc_s=tc * tsc, rebound_inst=dip,
                Hold=Hh, T=T)


def hold_schedule(p, L, ex):
    """exact optimal schedule h(t) (physical)."""
    Hh, T, tsc = ex['Hold'], ex['T'], ex['tsc']
    tt = np.concatenate([[0], np.geomspace(T * 1e-8, T, 400)])
    hv = [p['h1']] + [Hh.BD(x) * p['k'] / L for x in tt[1:]]
    ip = PchipInterpolator(np.sqrt(tt * tsc), hv)
    Ts = T * tsc
    return lambda t: max(float(ip(np.sqrt(min(max(t, 0), Ts)))), p['h2']), Ts


def rate_candidate(p, L, Rh, N=800):
    """ramp at -Rh until the surface stops cooling, then hold it; returns physical schedule and end time."""
    tsc, B1, B2, ts = scales(p, L)
    R = Rh * L / p['k'] * tsc
    T0 = exact(p, L)['T']
    tau = grid(6 * T0 + (B1 - B2) / R, 2 * N, 6 * T0 + (B1 - B2) / R + 0.5)
    tt, ths, Bs, ta, te = FVS(N).run_rate_optimal(B1, B2, ts, R, None, N // 2, None, tau=tau)
    ip = PchipInterpolator(tt * tsc, Bs * p['k'] / L)
    end = te * tsc
    return (lambda t: max(float(ip(min(max(t, 0), end))), p['h2'])), end, ta * tsc


def shape_sched(p, fam, T, Rh):
    g = SHAPES[fam][0]; h1, h2 = p['h1'], p['h2']
    return lambda t: max(h1 - (h1 - h2) * float(g(min(max(t, 0) / T, 1.0))), h1 - Rh * t, h2)


def min_duration(p, L, mk, lo, hi, thr, t_end_fac=4.0, N=800):
    """smallest parameter T such that the schedule mk(T) has rebound <= thr."""
    def ok(T):
        t, Ts = run_phys(p, L, mk(T), max(t_end_fac * T, T + 600.0), N=N)
        return rebound(t, Ts) <= thr
    while not ok(hi):
        hi *= 1.5
    while ok(lo) and lo > 1e-3:
        lo /= 1.5
    for _ in range(14):
        m = np.sqrt(lo * hi)
        if ok(m):
            hi = m
        else:
            lo = m
        if hi / lo < 1.002:
            break
    return hi


def specimen(L):
    p = dict(NOM)
    ex = exact(p, L)
    hopt, Ts = hold_schedule(p, L, ex)
    out = dict(L_mm=L * 1e3, **{k: v for k, v in ex.items() if k not in ('Hold',)})
    # surface history for instantaneous switch, exact optimum, rate candidate
    hR, TR, ta = rate_candidate(p, L, RH)
    out.update(T_rate_s=TR, t_hold_start_s=ta)
    # identical actuator constraint for every family; strict (1e-4 K) and measurable (0.1 K) criteria
    fams = {}
    for Rh in [RH, RSLOW]:
        res = {}
        hRr, TRr, tar = rate_candidate(p, L, Rh)
        for fam in ['linear', 'exponential', 'cosine', 'sqrt']:
            mk = lambda T, fam=fam, Rh=Rh: shape_sched(p, fam, T, Rh)
            Tstrict = min_duration(p, L, mk, 0.5 * Ts, 3 * Ts, STRICT)
            Tmeas = min_duration(p, L, mk, 0.2 * Ts, Tstrict, DTH)
            res[fam] = dict(T_strict=Tstrict, T_measurable=Tmeas)
            print(L, Rh, fam, res[fam], flush=True)
        # near-optimal (rate-limited ramp-then-hold candidate): strict by construction;
        # measurable version = uniform time compression c of the candidate with rebound <= DTH
        mkc = lambda T, hRr=hRr, TRr=TRr, Rh=Rh: (lambda t: max(hRr(t * TRr / T), p['h1'] - Rh * t, p['h2']))
        Tm = min_duration(p, L, mkc, 0.2 * TRr, TRr, DTH)
        t, Tt = run_phys(p, L, hRr, 3 * TRr + 600, N=800)
        res['near_optimal'] = dict(T_strict=TRr, T_measurable=Tm, rebound_at_T_strict=rebound(t, Tt), t_hold_start_s=tar)
        print(L, Rh, 'near_optimal', res['near_optimal'], flush=True)
        fams['R=%g' % Rh] = res
    out['families'] = fams
    out['rate_sweep'] = []
    for Rh in [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]:
        _, TRr, tar = rate_candidate(p, L, Rh)
        out['rate_sweep'].append(dict(R=Rh, T_R_s=TRr, t_hold_start_s=tar, T_R_over_Tstar=TRr / Ts))
    res = fams['R=%g' % RH]
    # histories for figures
    hist = {}
    tend = max(3 * Ts, 1.3 * res['linear']['T_strict'], 900.0)
    for name, hf in [('instant', lambda t: p['h2']), ('exact_optimum', hopt), ('near_optimal', hR),
                     ('linear_at_T_rate', shape_sched(p, 'linear', TR, RH)),
                     ('exponential_at_T_rate', shape_sched(p, 'exponential', TR, RH)),
                     ('linear_min', shape_sched(p, 'linear', res['linear']['T_strict'], RH))]:
        t, T = run_phys(p, L, hf, tend, N=800)
        j = np.unique(np.linspace(0, len(t) - 1, 600).astype(int))
        hist[name] = dict(t=t[j].tolist(), T=T[j].tolist(), h=[hf(x) for x in t[j]], rebound=rebound(t, T))
    out['hist'] = hist
    out['schedule_rate'] = dict(t=np.linspace(0, TR * 1.2, 300).tolist(), h=[hR(x) for x in np.linspace(0, TR * 1.2, 300)])
    out['schedule_opt'] = dict(t=np.linspace(0, Ts * 1.2, 300).tolist(), h=[hopt(x) for x in np.linspace(0, Ts * 1.2, 300)])
    return out, hR, TR


def monte_carlo(L, hR, TR, n=200, seed=7):
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        p = dict(NOM)
        p['k'] = rng.uniform(0.11, 0.21)
        rc = NOM['rho'] * NOM['cp'] * rng.uniform(0.9, 1.1); p['cp'] = rc / p['rho']
        p['h1'] = NOM['h1'] * rng.uniform(0.8, 1.2); p['h2'] = NOM['h2'] * rng.uniform(0.75, 1.25)
        ex = exact(p, L)
        # nominal near-optimal schedule applied open loop, rescaled to this sample's h1/h2 endpoints
        f = lambda t, p=p: p['h2'] + (hR(t) - NOM['h2']) * (p['h1'] - p['h2']) / (NOM['h1'] - NOM['h2'])
        t, T = run_phys(p, L, f, 3 * TR + 600)
        rb = rebound(t, T)
        # minimal stretch s of the nominal schedule giving rebound <= DTH for this sample
        def rb_s(s):
            g = lambda tt: f(tt / s)
            t2, T2 = run_phys(p, L, g, 3 * TR * s + 600)
            return rebound(t2, T2)
        if rb <= DTH:
            s_need = 1.0
        else:
            lo, hi = 1.0, 2.0
            while rb_s(hi) > DTH:
                hi *= 1.5
            for _ in range(10):
                m = 0.5 * (lo + hi)
                if rb_s(m) <= DTH:
                    hi = m
                else:
                    lo = m
            s_need = hi
        rows.append(dict(k=p['k'], rhocp=rc, h1=p['h1'], h2=p['h2'], Tstar_s=ex['Tstar_s'], rebound_inst=ex['rebound_inst'],
                         rebound_nominal_schedule=rb, stretch_needed=s_need))
        if i % 20 == 0:
            print(L, i, rows[-1], flush=True)
    return rows


if __name__ == '__main__':
    t0 = time.time()
    OUT = os.path.join(H, 'results'); os.makedirs(OUT, exist_ok=True)
    allres = {}
    # thickness selection sweep (nominal)
    sweep = []
    for Lmm in [2, 3, 4, 5, 6, 8, 10, 12, 15]:
        ex = exact(dict(NOM), Lmm * 1e-3)
        sweep.append(dict(L_mm=Lmm, rebound_inst=ex['rebound_inst'], Tstar_s=ex['Tstar_s'], tinst_s=ex['tinst_s'], tc_s=ex['tc_s'],
                          B1=ex['B1'], ts=ex['ts']))
        print(sweep[-1], flush=True)
    allres['sweep'] = sweep
    for L in [5e-3, 10e-3]:
        out, hR, TR = specimen(L)
        out['mc'] = monte_carlo(L, hR, TR)
        allres['%dmm' % round(L * 1e3)] = out
        json.dump(allres, open(os.path.join(OUT, 'pla.json'), 'w'), default=float)
        print('done', L, '%.0fs' % (time.time() - t0), flush=True)
