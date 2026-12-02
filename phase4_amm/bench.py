"""Task 2 driver: optimal-control benchmark against Theorem 1 and the rate-limited candidate.

  python bench.py lp    -> results/bench_lp.json   (convex LP transcription, no rate bound)
  python bench.py nlp   -> results/bench_nlp.json  (non-convex NLP, rate bound, multistart)
"""
import json, os, sys, time
from common import *
from optimal import Hold
from fv_sched import FVS, grid
from ocp import lp_min_time_c, ShootingNLP, Disc

L5, L10 = 5e-3, 10e-3
TSC5, TSC10 = 0.005 ** 2 / (0.15 / (1240 * 1800)), 0.01 ** 2 / (0.15 / (1240 * 1800))
CASES = {
    'weak':            dict(B1=2.0, B2=1.9931452776413994, ts=0.5),
    'finite':          dict(B1=2.0, B2=1.0, ts=0.1),
    'near_insulation': dict(B1=2.0, B2=0.002, ts=0.1),
    'PLA_5mm':         dict(B1=45 * L5 / 0.15, B2=8 * L5 / 0.15, ts=60 / TSC5),
    'PLA_10mm':        dict(B1=45 * L10 / 0.15, B2=8 * L10 / 0.15, ts=60 / TSC10),
}


def replay_fvs(B1, ts, tau, B, T, N=800):
    """independent check: replay the optimised coefficient through the Crank-Nicolson FV solver."""
    Bf = lambda t: float(np.interp(t, tau, B))
    tg = grid(T, 2 * N, max(4 * T, T + 1.0))
    tt, ths, _ = FVS(N).run_schedule(B1, ts, Bf, None, N // 2, None, tau=tg)
    return drawdown(ths[tt >= (LAYER / N) ** 2]), drawdown(ths)


def run_lp():
    out = {}
    for name, c in CASES.items():
        meshes = [(200, 50), (400, 100), (800, 200)] if name == 'weak' else [(50, 50), (100, 100), (200, 200)]
        Hh = Hold(c['B1'], c['ts']); Ts = Hh.Tstar(c['B2'])
        rows = []
        for N, K in meshes:
            r = lp_min_time_c(c['B1'], c['B2'], c['ts'], N, K, scan=(N == meshes[1][0]))
            tau = np.array(r['tau']); B = np.array(r['B']); Kc = r['Kc']
            # distance to the Theorem-1 schedule max(B_D, B2) on the transition (excluding the first 3 levels)
            t_in = tau[3:Kc + 1]
            BD = np.array([max(Hh.BD(min(t, Ts)), c['B2']) for t in t_in])
            r['max_abs_B_minus_opt'] = float(np.max(np.abs(B[3:Kc + 1] - BD)))
            r['rel_L1_B_minus_opt'] = float(np.trapezoid(np.abs(B[3:Kc + 1] - BD), t_in) / np.trapezoid(np.abs(BD - c['B2']) + 1e-300, t_in))
            r['fvs_decrease_outside'], r['fvs_decrease_all'] = replay_fvs(c['B1'], c['ts'], tau, B, r['T'])
            r['gap'] = (r['T'] - Ts) / Ts
            r.update(N=N, K=K)
            if N != meshes[-1][0]:
                r.pop('tau'); r.pop('B'); r.pop('s')
            rows.append(r)
            print(name, N, K, 'T=%.6g gap=%.3e cpu=%.1fs nlp=%d res=%.1e/%.1e/%.1e fvs=%.1e mono=%s' % (
                r['T'], r['gap'], r['cpu_s'], r['n_lp'], r['res_eq'], r['res_ineq'], r['res_resim'], r['fvs_decrease_all'], r.get('scan_monotone')), flush=True)
        T1, T2 = rows[-2]['T'], rows[-1]['T']
        ext = 2 * T2 - T1
        out[name] = dict(case=c, Tstar=Ts, rows=rows, T_richardson=ext, gap_richardson=(ext - Ts) / Ts,
                         order=float(np.log2(abs(rows[0]['T'] - rows[1]['T']) / abs(rows[1]['T'] - rows[2]['T']))))
        json.dump(out, open(os.path.join(H, 'results', 'bench_lp.json'), 'w'), default=float)
    # separate spatial / temporal convergence for the finite case
    c = CASES['finite']; Ts = Hold(c['B1'], c['ts']).Tstar(c['B2'])
    sep = dict(space=[], time=[])
    for N in (25, 50, 100, 200, 400):
        r = lp_min_time_c(c['B1'], c['B2'], c['ts'], N, 200, scan=False)
        sep['space'].append(dict(N=N, K=200, T=r['T'], gap=(r['T'] - Ts) / Ts, cpu_s=r['cpu_s'], res_ineq=r['res_ineq']))
        print('space', sep['space'][-1], flush=True)
    for K in (25, 50, 100, 200, 400):
        r = lp_min_time_c(c['B1'], c['B2'], c['ts'], 400, K, scan=False)
        sep['time'].append(dict(N=400, K=K, T=r['T'], gap=(r['T'] - Ts) / Ts, cpu_s=r['cpu_s'], res_ineq=r['res_ineq']))
        print('time', sep['time'][-1], flush=True)
    out['finite_separate'] = sep
    json.dump(out, open(os.path.join(H, 'results', 'bench_lp.json'), 'w'), default=float)


def candidate(B1, B2, ts, R, N=1600):
    Ts = Hold(B1, ts).Tstar(B2)
    tau = grid(4 * Ts + (B1 - B2) / R, 2 * N, 4 * Ts + (B1 - B2) / R + 1.0)
    t0 = time.time()
    tt, ths, Bs, ta, te = FVS(N).run_rate_optimal(B1, B2, ts, R, None, N // 2, None, tau=tau)
    return dict(T_R=te, t_hold=ta, cpu_s=time.time() - t0, tt=tt, Bs=Bs)


def run_nlp():
    out = {}
    lamcases = [('weak', 1.0), ('finite', 0.4), ('finite', 1.0), ('finite', 5.0), ('near_insulation', 1.0),
                ('PLA_5mm', None), ('PLA_10mm', None), ('finite', 'inf')]
    rng = np.random.default_rng(2026)
    for name, lam in lamcases:
        c = CASES[name]; Ts = Hold(c['B1'], c['ts']).Tstar(c['B2']); D = c['B1'] - c['B2']
        if lam == 'inf':
            R = 1e6; key = name + '_norate'
        elif lam is None:   # PLA, slow fan R_h = 0.1 W m^-2 K^-1 s^-1
            Lm = L5 if name == 'PLA_5mm' else L10; tsc = TSC5 if name == 'PLA_5mm' else TSC10
            R = 0.1 * Lm / 0.15 * tsc; key = name + '_R0.1'
        else:
            R = lam * D / Ts; key = '%s_lam%g' % (name, lam)
        cand = candidate(c['B1'], c['B2'], c['ts'], R) if lam != 'inf' else None
        TR = cand['T_R'] if cand else Ts
        meshes = [(200, 60, 12), (400, 120, 24), (800, 240, 48)] if name == 'weak' else [(50, 60, 12), (100, 120, 24), (200, 240, 48)]
        res = dict(case=c, R=R, Tstar=Ts, T_R=TR, t_hold=cand['t_hold'] if cand else None, cand_cpu_s=cand['cpu_s'] if cand else None, meshes=[])
        for N, K, J in meshes:
            P = ShootingNLP(c['B1'], c['B2'], c['ts'], R, N=N, J=J, K=K, M=K // 2, Tsc=TR)
            starts = []
            for kind in ['linear', 'sqrt', 'exponential', 'cosine', 'random', 'random']:
                starts.append((kind, P.init(kind, 1.5 * TR, rng)))
            if cand:
                starts.append(('candidate', P.init_from(cand['tt'], cand['Bs'], 1.05 * TR)))
            runs = []
            for kind, z0 in starts:
                try:
                    r = P.solve(z0)
                except Exception as e:
                    r = dict(T=np.nan, success=False, message=str(e), cpu_s=np.nan)
                r['init'] = kind
                ok = r['success'] and r.get('viol_mono', 1) < 1e-9 and r.get('viol_rate_over_R', 1) < 1e-6
                r['feasible_converged'] = bool(ok)
                runs.append(r)
            good = [r for r in runs if r['feasible_converged']]
            best = min(good, key=lambda r: r['T']) if good else None
            Ts_f = [r['T'] for r in good]
            m = dict(N=N, K=K, J=J, runs=runs, n_ok=len(good), T_best=best['T'] if best else np.nan,
                     T_spread=(max(Ts_f) - min(Ts_f)) / min(Ts_f) if good else np.nan,
                     gap_vs_candidate=(best['T'] - TR) / TR if best else np.nan, gap_vs_Tstar=(best['T'] - Ts) / Ts if best else np.nan)
            if best:
                Bn = np.array(best['Bn']); nodes = np.linspace(0, best['T'], J + 1)
                m['best_nodes'] = nodes.tolist(); m['best_B'] = Bn.tolist()
                m['fvs_decrease_outside'], m['fvs_decrease_all'] = replay_fvs(c['B1'], c['ts'], nodes, Bn, best['T'])
            res['meshes'].append(m)
            print(key, N, K, J, 'ok %d/%d best %.6g spread %.2e gapR %.3e fvs %.1e cpu %.1f' % (
                m['n_ok'], len(runs), m['T_best'], m['T_spread'], m['gap_vs_candidate'], m.get('fvs_decrease_all', np.nan),
                np.nansum([r['cpu_s'] for r in runs])), flush=True)
        if cand:
            res['cand_tt'] = cand['tt'][::max(1, len(cand['tt']) // 800)].tolist(); res['cand_B'] = cand['Bs'][::max(1, len(cand['tt']) // 800)].tolist()
        out[key] = res
        json.dump(out, open(os.path.join(H, 'results', 'bench_nlp.json'), 'w'), default=float)


if __name__ == '__main__':
    {'lp': run_lp, 'nlp': run_nlp}[sys.argv[1]]()
