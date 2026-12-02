"""Figure 7 (steel demonstration only) and Figures 8-11 (PLA specimen predictions) for manuscript v2."""
import os, sys, json, warnings
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', 'phase2_switching')); sys.path.insert(0, os.path.join(H, '..', 'code'))
warnings.filterwarnings('ignore')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R = os.path.join(H, 'results'); FIG = os.path.join(H, 'figures'); os.makedirs(FIG, exist_ok=True)
C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
INK, INK2, GRID = '#191919', '#666666', '#e3e3e3'
FAM = {'optimal': C[0], 'near_optimal': C[6], 'sqrt': C[1], 'linear': C[2], 'exponential': C[3], 'cosine': C[4], 'instant': INK}
SPEC = {'5mm': C[0], '10mm': C[1]}
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
                     'lines.linewidth': 1.6, 'legend.frameon': False, 'axes.spines.top': False,
                     'axes.spines.right': False, 'savefig.dpi': 300})
d = json.load(open(os.path.join(R, 'pla.json')))
mc2 = json.load(open(os.path.join(R, 'pla_mc2.json'))) if os.path.exists(os.path.join(R, 'pla_mc2.json')) else None
DH_R = 37.0


def save(fig, n):
    fig.savefig(os.path.join(FIG, n + '.png'), bbox_inches='tight'); fig.savefig(os.path.join(FIG, n + '.pdf'), bbox_inches='tight')
    plt.close(fig)


def realised(T, R):
    return max(T, DH_R / R)


def fig7():
    demo = json.load(open(os.path.join(H, '..', 'phase2_switching', 'results', 'demo.json')))
    name = [k for k in demo if k.startswith('Steel')][0]; r = demo[name]
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.9))
    t = np.array(r['curve_tau_s'])
    ax[0].plot(t, r['curve_h_opt'], color=FAM['optimal'], lw=2, label='exact optimum (%.1f s)' % r['optimal_min_s'])
    ax[0].plot(t, r['curve_h_rate'], color=FAM['near_optimal'], lw=1.2, ls='--', label='rate-limited candidate (%.1f s)' % r['rate_opt_s'])
    ax[0].plot(t, r['curve_h_lin'], color=FAM['linear'], lw=1.2, label='shortest linear (%.0f s)' % r['linear_min_s'])
    ax[0].set_xlabel('time after transition start (s)'); ax[0].set_ylabel(r'$h$ (W m$^{-2}$ K$^{-1}$)')
    ax[0].set_yscale('log'); ax[0].legend(fontsize=6.8); ax[0].set_title('(a) convection schedules', fontsize=8.5, loc='left')
    for key, col, ls, lab in [('instant', INK, '--', 'instantaneous'), ('linear', FAM['linear'], '-', 'linear, duration $T^*$'),
                              ('optimal', FAM['optimal'], '-', 'exact optimum'), ('linear_min', FAM['linear'], ':', 'shortest linear')]:
        h = r['hist'][key]
        ax[1].plot(h['t_s'], h['T'], color=col, ls=ls, lw=2 if key == 'optimal' else 1.2, label=lab)
    ax[1].set_xlabel('time after transition start (s)'); ax[1].set_ylabel(r'surface temperature ($^\circ$C)')
    ax[1].set_title('(b) surface temperature (model)', fontsize=8.5, loc='left'); ax[1].legend(fontsize=6.8)
    ax[1].set_xlim(0, min(1.2 * r['linear_min_s'], max(r['hist']['optimal']['t_s'])))
    fig.tight_layout(); save(fig, 'fig7_steel_demo')


def fig8():
    sw = d['sweep']
    L = [s['L_mm'] for s in sw]
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.9))
    ax[0].plot(L, [s['rebound_inst'] for s in sw], 'o-', color=INK, ms=3.5, lw=1.2, label='nominal properties')
    for key, Lm in [('5mm', 5), ('10mm', 10)]:
        ri = np.array([r['rebound_inst'] for r in d[key]['mc']])
        q = np.percentile(ri, [5, 50, 95])
        ax[0].errorbar([Lm], [d[key]['rebound_inst']], yerr=[[d[key]['rebound_inst'] - q[0]], [q[2] - d[key]['rebound_inst']]],
                       fmt='s', color=SPEC[key], ms=6, capsize=3, lw=1.4, label='%s specimen, 5-95%% range' % key.replace('mm', ' mm'))
    ax[0].set_xlabel('specimen thickness (mm)'); ax[0].set_ylabel('predicted rebound, abrupt switch (K)')
    ax[0].set_ylim(0, 5.2); ax[0].legend(fontsize=6.8, loc='lower right')
    ax[0].set_title('(a) rebound after an abrupt 45 to 8 W m$^{-2}$K$^{-1}$ switch', fontsize=8.2, loc='left')
    ax[1].plot(L, [s['tinst_s'] for s in sw], 'o-', color=C[2], ms=3.5, lw=1.2, label=r'time of rebound peak $t^*_{\rm inst}$')
    ax[1].plot(L, [s['Tstar_s'] for s in sw], 'o-', color=FAM['optimal'], ms=3.5, lw=1.6, label=r'minimum reversal-free duration $T^*$')
    ax[1].plot(L, [s['tc_s'] for s in sw], 'o--', color=INK2, ms=3.5, lw=1.0, label=r'recovery time $t_{c,\rm inst}$')
    for Lm in (5, 10):
        ax[1].axvline(Lm, color=GRID, lw=3, zorder=0)
    ax[1].set_xlabel('specimen thickness (mm)'); ax[1].set_ylabel('time after switch start (s)')
    ax[1].legend(fontsize=6.8); ax[1].set_title('(b) characteristic times (nominal properties)', fontsize=8.2, loc='left')
    fig.tight_layout(); save(fig, 'fig8_pla_thickness')


def fig9():
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
    for j, key in enumerate(['5mm', '10mm']):
        o = d[key]; hist = o['hist']; TR = o['T_rate_s']
        for name, col, ls, lw, lab in [('instant', INK, '--', 1.1, 'abrupt switch'),
                                       ('linear_at_T_rate', FAM['linear'], '-', 1.1, 'linear ramp, %.0f s' % TR),
                                       ('exponential_at_T_rate', FAM['exponential'], '-', 1.1, 'exponential ramp, %.0f s' % TR),
                                       ('near_optimal', FAM['near_optimal'], '-', 2.0, 'near-optimal candidate, %.0f s' % TR)]:
            h = hist[name]
            ax[j].plot(h['t'], h['T'], color=col, ls=ls, lw=lw, label='%s (rebound %.2f K)' % (lab, h['rebound']) if h['rebound'] > 0.005 else lab + ' (no rebound)')
        ax[j].set_xlim(0, 2.2 * TR); ax[j].set_xlabel('time after transition start (s)')
        ax[j].set_ylabel(r'predicted surface temperature ($^\circ$C)')
        ax[j].set_title('(%s) %s PLA specimen' % ('ab'[j], key.replace('mm', ' mm')), fontsize=8.5, loc='left')
        ax[j].legend(fontsize=6.4, loc='lower left')
    fig.tight_layout(); save(fig, 'fig9_pla_histories')


def fig10():
    fig = plt.figure(figsize=(7.4, 5.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
    fams = ['near_optimal', 'exponential', 'cosine', 'linear']
    lab = {'near_optimal': 'near-optimal candidate', 'exponential': 'exponential', 'cosine': 'cosine', 'linear': 'linear'}
    from pla import shape_sched, NOM, RH, rate_candidate
    for j, key in enumerate(['5mm', '10mm']):
        a = fig.add_subplot(gs[0, j]); o = d[key]; F = o['families']['R=2']
        Lm = 5e-3 if key == '5mm' else 10e-3
        tmax = 1.1 * F['linear']['T_strict']; t = np.linspace(0, tmax, 600)
        hR, TR, _ = rate_candidate(dict(NOM), Lm, RH)
        a.plot(t, [hR(x) for x in t], color=FAM['near_optimal'], lw=2.0, label='%s (%.0f s)' % (lab['near_optimal'], TR))
        for fam in ['exponential', 'cosine', 'linear']:
            T = F[fam]['T_strict']; f = shape_sched(dict(NOM), fam, T, RH)
            a.plot(t, [f(x) for x in t], color=FAM[fam], lw=1.2, label='%s (%.0f s)' % (lab[fam], T))
        a.set_xlabel('time after transition start (s)'); a.set_ylabel(r'$h$ (W m$^{-2}$ K$^{-1}$)')
        a.set_title('(%s) %s: shortest reversal-free schedules' % ('ab'[j], key.replace('mm', ' mm')), fontsize=8.2, loc='left')
        a.legend(fontsize=6.5)
    a = fig.add_subplot(gs[1, :])
    rows = []
    for key in ['5mm', '10mm']:
        F = d[key]['families']['R=2']
        rows.append((key, 'exact limit $T^*$', d[key]['Tstar_s'], None))
        for fam in fams:
            rows.append((key, lab[fam], realised(F[fam]['T_strict'], RH), realised(F[fam]['T_measurable'], RH)))
    y = np.arange(len(rows))[::-1].astype(float); y[:5] += 0.8
    for yi, (key, name, Ts, Tm) in zip(y, rows):
        col = FAM['optimal'] if name.startswith('exact') else FAM[[f for f in fams if lab[f] == name][0]]
        a.barh(yi, Ts, 0.7, color=col, alpha=0.95)
        if Tm is not None:
            a.plot([Tm, Tm], [yi - 0.35, yi + 0.35], color=INK, lw=1.6)
        a.text(Ts + 15, yi, '%.0f s' % Ts, va='center', fontsize=6.8, color=INK)
    a.set_yticks(y); a.set_yticklabels(['%s, %s' % (k.replace('mm', ' mm'), n) for k, n, _, _ in rows], fontsize=7)
    a.set_xlabel('transition duration (s)'); a.grid(axis='y', visible=False)
    a.set_xlim(0, 1.12 * max(r[2] for r in rows))
    a.set_title('(c) minimum durations, nominal properties, fan rate limit 2 W m$^{-2}$K$^{-1}$ s$^{-1}$ '
                '(bars: rebound $<10^{-4}$ K; ticks: rebound $\\leq$ 0.1 K)', fontsize=8.0, loc='left')
    fig.tight_layout(); save(fig, 'fig10_pla_schedules_durations')


def fig11():
    fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.9), gridspec_kw=dict(width_ratios=[1, 1, 1.1]))
    for key in ['5mm', '10mm']:
        mc = d[key]['mc']
        k = np.array([r['k'] for r in mc]); rb = np.array([r['rebound_nominal_schedule'] for r in mc])
        ax[0].plot(k, np.maximum(rb, 1e-4), 'o', ms=2.8, color=SPEC[key], alpha=0.75, mec='none', label=key.replace('mm', ' mm'))
        s = np.sort([r['stretch_needed'] for r in mc])
        ax[1].step(s, np.arange(1, len(s) + 1) / len(s), where='post', color=SPEC[key], label=key.replace('mm', ' mm'))
    ax[0].set_yscale('log'); ax[0].axhline(0.1, color=INK, lw=0.9, ls='--'); ax[0].text(0.112, 0.13, '0.1 K threshold', fontsize=6.8)
    ax[0].set_xlabel(r'conductivity $k$ (W m$^{-1}$K$^{-1}$)'); ax[0].set_ylabel('rebound, nominal schedule (K)')
    ax[0].set_title('(a) nominal candidate, open loop', fontsize=8.2, loc='left'); ax[0].legend(fontsize=6.8, loc='center right', bbox_to_anchor=(1.0, 0.3), framealpha=0.9, frameon=True, edgecolor='none')
    ax[1].set_xlabel('time-stretch factor needed'); ax[1].set_ylabel('fraction of samples')
    ax[1].set_title('(b) stretch for rebound $\\leq$ 0.1 K', fontsize=8.2, loc='left'); ax[1].legend(fontsize=6.8, loc='lower right')
    if mc2:
        names = ['near-optimal', 'exponential', 'cosine', 'linear']; cols = [FAM['near_optimal'], FAM['exponential'], FAM['cosine'], FAM['linear']]
        x = np.arange(len(names)); w = 0.38
        for j, key in enumerate(['5mm', '10mm']):
            m = mc2[key]; v = [m['near_opt_conservative_T']] + [realised(m['conservative'][f], RH_) for f in ['exponential', 'cosine', 'linear']]
            ax[2].bar(x + (j - 0.5) * w, v, w, color=cols, alpha=1.0 if j == 0 else 0.55, edgecolor='white')
            for xi, vi in zip(x + (j - 0.5) * w, v):
                ax[2].text(xi, vi + 20, '%.0f' % vi, ha='center', fontsize=5.8, rotation=90)
        ax[2].set_xticks(x); ax[2].set_xticklabels(names, fontsize=6.8, rotation=20)
        ax[2].set_ylabel('conservative duration (s)'); ax[2].grid(axis='x', visible=False)
        ax[2].set_title('(c) conservative open-loop (solid 5 mm, light 10 mm)', fontsize=7.6, loc='left')
        ax[2].set_ylim(0, 1.2 * max(realised(mc2['10mm']['conservative']['linear'], RH_), mc2['10mm']['near_opt_conservative_T']))
    fig.tight_layout(); save(fig, 'fig11_pla_robustness')


RH_ = 2.0
if __name__ == '__main__':
    sys.path.insert(0, H)
    fig7(); fig8(); fig9(); fig10(); fig11(); print('ok')
