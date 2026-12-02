"""Generate figs_final.py from the archived phase4_amm/figs_amm.py and run it.

Cosmetic changes only: larger fonts (readable at the 16 cm text width), notation (X for the physical
coordinate, R_h for the physical rate bound), and labels that separate proved limits, numerical results,
estimates and residuals.  Data come from the same archived JSON files; Fig. B reruns the same deterministic
FV profile computation as the archived script, and Fig. Rate is re-plotted from phase2 rate.json/rate_weak.json.
Every text substitution is asserted to occur exactly the stated number of times.

Usage:  python make_figs_final.py [A B C ...]
"""
import os, re, sys, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.abspath(os.path.join(HERE, '..', '..'))
SRC = os.path.join(WORK, 'phase4_amm', 'figs_amm.py')
OUT = os.path.join(HERE, 'figs_final.py')
FIGDIR = os.path.abspath(os.path.join(HERE, '..', 'figures'))

s = open(SRC).read()

SUBS = [
    # output location and base fonts
    ("FIG = os.path.join(H, 'figures'); os.makedirs(FIG, exist_ok=True)",
     "FIG = %r; os.makedirs(FIG, exist_ok=True)" % FIGDIR, 1),
    ("plt.rcParams.update({'font.size': 8.5, 'axes.titlesize': 8.5, 'legend.fontsize': 6.8})",
     "plt.rcParams.update({'font.size': 10, 'axes.titlesize': 10, 'legend.fontsize': 8.2, 'axes.labelsize': 10, 'xtick.labelsize': 9.5, 'ytick.labelsize': 9.5})", 1),
    # Fig A: physical coordinate X, thickness wording, physical rate bound
    ("'insulated\\n(symmetry)'", "'insulated\\n(or mid-plane)'", 1),
    ("r'$x=0$'", "r'$X=0$'", 1), ("r'$x=\\ell$'", "r'$X=\\ell$'", 1),
    ("r'$\\rho c\\,T_t = k\\,T_{xx}$'", "r'$\\rho c_p\\,T_t = k\\,T_{XX}$'", 1),
    ("r'$T(x,0)=T_0$'", "r'$T(X,0)=T_0$'", 1),
    ("r'$T_x=0$'", "r'$T_X=0$'", 1),
    ("r'$-kT_x=h(t)\\,(T-T_\\infty)$'", "r'$-kT_X=h(t)\\,(T-T_\\infty)$'", 1),
    ("'(a) slab, half-thickness $\\\\ell$, convective surface'", "'(a) slab of thickness $\\\\ell$ (half-thickness if cooled on both faces)'", 1),
    ("r'(no reversal), $|\\dot h|\\leq R$'", "r'(no reversal), $\\dot h\\geq -R_h$'", 1),
    # Fig C: the linear ramp satisfies the necessary bound but reverses (uniqueness)
    ("label='linear ramp, duration $T^*$'", "label='linear ramp, duration $T^*$: above $B_D$, yet reverses'", 1),
    ("'(a) necessary bound $B\\\\geq B_D$ and optimum ($B_1=2$, $t_s=0.1$)'", "'(a) necessary bound $B\\\\geq B_D$ and unique optimum'", 1),
    # Fig D: proved limits vs numerical maps vs conjecture
    ("r'weak limit $\\pi^2/4$'", "r'proved weak limit $\\pi^2/4$ (Thm 2); no value below: Conj. 1'", 1),
    ("'near-insulation limit 4'", "'proved near-insulation limit 4 (Thm 3)'", 1),
    # Fig E
    ("'(a) transcription: convergence to $T^*$'", "'(a) numerical convergence to $T^*$'", 1),
    ("'(c) feasibility residuals'", "'(c) residuals (not optimality certificates)'", 1),
    # Fig F
    ("label='Richardson-extrapolated'", "label='Richardson estimate'", 1),
    ("'gap (%): LP vs $T^*$; NLP vs candidate $T_R$'", "'gap (%): LP vs exact $T^*$; NLP (local) vs candidate $T_R$'", 1),
    ("'(c) optimality gaps'", "'(c) gaps: finest mesh and estimate'", 1),
    # Fig G: observed frequency vs upper confidence bound
    ("ax[1 + j].set_ylabel('failure rate, rebound $>0.1$ K (%)')", "ax[1 + j].set_ylabel('observed failures, rebound $>0.1$ K (%)')", 1),
    ("'(%s) %s: failures (95%% upper bound)'", "'(%s) %s: observed rate, bar to 95%% CP bound'", 1),
    # Fig Demo: physical rate bound notation and consistent criterion
    ("'plain: 5 mm, hatched: 10 mm\\nsolid: $R=2$, light: $R=0.1$'", "'plain: 5 mm, hatched: 10 mm\\nsolid: $R_h=2$, light: $R_h=0.1$'", 1),
    ("'(d) PLA: same actuator limit'", "'(d) PLA, strict criterion, same limiter'", 1),
    ("'(e) steel plate: schedules ($R=1000$)'", "'(e) steel: realized $h$ ($R_h=1000$)'", 1),
    ("'(f) steel plate: surface temperature'", "'(f) steel: surface temperature'", 1),
    ("'(%s) PLA %d mm, all ramps lasting %.0f s'", "'(%s) PLA %d mm, all lasting %.0f s'", 1),
    ("'near_optimal': 'candidate'}", "'near_optimal': 'candidate'}", 1),
]
for old, new, n in SUBS:
    c = s.count(old)
    assert c == n, (old, c)
    s = s.replace(old, new)


# fonts: every explicit size is enlarged (final size is ~0.81 x this value at 16 cm width)
def big(m):
    v = float(m.group(1))
    return 'fontsize=%.1f' % max(8.0, round(1.2 * v, 1))


s = re.sub(r'fontsize=(\d+(?:\.\d+)?)', big, s)

# Fig Rate: re-plot from the archived phase2 data instead of copying the old image
NEW_RATE = r'''
def figRate():
    R2r = os.path.join(W, 'phase2_switching', 'results')
    rate = json.load(open(os.path.join(R2r, 'rate.json'))); rw = json.load(open(os.path.join(R2r, 'rate_weak.json')))
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
    lam = np.logspace(-1, 1.5, 200)
    ax[0].loglog(lam, [f_rate(l) for l in lam], color=INK, lw=1.3, label='weak-limit law (Theorem 4)')
    ax[0].loglog(lam, 1 / lam, color=INK2, lw=0.9, ls=':', label='linear ramp at max. rate')
    for tag, col in [('baseline', C[1]), ('B1=0.5', C[0]), ('B1=10', C[2])]:
        r = [x for x in rate if x['case'] == tag]
        lab = {'baseline': '$B_1=2$', 'B1=0.5': '$B_1=0.5$', 'B1=10': '$B_1=10$'}[tag]
        ax[0].loglog([x['lam'] for x in r], [x['ratio'] for x in r], 'o', ms=4.5, color=col, mec='white', mew=0.6,
                     label='FV candidate, ' + lab)
    ax[0].loglog([x['lam'] for x in rw], [x['ratio'] for x in rw], 's', ms=5, color=C[6], mfc='none', label='FV candidate, weak')
    ax[0].axvline(np.pi ** 2 / 16, color=INK2, lw=0.7, ls='--')
    ax[0].set_xlabel(r'$\lambda=R\,T^*/\Delta$'); ax[0].set_ylabel(r'$T_R/T^*$'); ax[0].set_ylim(0.9, 6)
    title(ax[0], '(a) rate-limited minimum duration'); ax[0].legend(fontsize=8.0)
    for k, l in enumerate([0.62, 1.0, 2.0, 5.0]):
        a = (np.pi / 4) ** 2 / l ** 2; rho = l
        t = np.linspace(0, 2.0, 400)
        ax[1].plot(t, 1 - phi_rate(t, rho, a), color=C[k], label=r'$\lambda=%g$' % l)
    tt = np.linspace(0, 2, 400)
    ax[1].plot(tt, 1 - np.minimum(np.sqrt(tt), 1), color=INK, lw=1.0, ls='--', label='no rate bound')
    ax[1].set_xlabel(r'$\tau/T^*$'); ax[1].set_ylabel(r'$(B-B_2)/\Delta$')
    title(ax[1], '(b) weak-limit optima: ramp, then hold'); ax[1].legend(fontsize=8.2)
    fig.tight_layout(); save(fig, 'figRate_rate')
'''
a = s.index('def figRate():')
b = s.index('# ------------------------------------------------------------------ consolidated: engineering demonstrations')
s = s[:a] + NEW_RATE.lstrip() + '\n\n' + s[b:]
POST = [
    # ---- global legend background so legends never hide data illegibly
    ("plt.rcParams.update({'font.size': 10,", "plt.rcParams.update({'legend.frameon': True, 'legend.framealpha': 0.9, 'legend.edgecolor': 'none', 'legend.borderpad': 0.3, 'font.size': 10,", 1),
    # ---- A
    ("    a.text(0.75, 0.2, 'insulated\\n(or mid-plane)', ha='left', fontsize=8.2, color=INK2)\n", "", 1),
    ("a.text(1.35, 2.8, r'$T_X=0$', ha='center', fontsize=10.2, rotation=90, va='center')",
     "a.text(1.35, 2.8, r'insulated: $T_X=0$', ha='center', fontsize=10.2, rotation=90, va='center')", 1),
    ("b.set_ylim(0, 1.15); b.set_xlim(-1, 3)", "b.set_ylim(-0.32, 1.15); b.set_xlim(-1, 3)", 1),
    ("b.text(T / 2, 0.08, 'transition\\n(duration $T$)'", "b.text(T / 2, -0.27, 'transition\\n(duration $T$)'", 1),
    ("b.text(1.55, 0.62, r'constraint: $T_s(t)$ monotone' + '\\n' + r'(no reversal), $\\dot h\\geq -R_h$', fontsize=8.6, color=INK)",
     "b.text(1.45, 0.5, 'constraint: no reversal\\nof $T_s(t)$; actuator:\\n' + r'$\\dot h\\geq -R_h$', fontsize=8.6, color=INK, linespacing=1.5)", 1),
    # ---- B
    ("fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.75))", "fig, ax = plt.subplots(1, 3, figsize=(7.8, 3.1))", 1),
    ("title(ax[0], '(a) abrupt switch: profiles $\\\\theta(x,\\\\tau)$')", "title(ax[0], '(a) abrupt switch')", 1),
    ("title(ax[1], '(b) optimal schedule: surface held')", "title(ax[1], '(b) optimal schedule')", 1),
    ("ax[2].legend(handles=[l1, l2, l3, l4], loc='upper center', fontsize=8.0, ncol=2)",
     "ax[2].legend(handles=[l1, l2, l3, l4], loc='upper center', fontsize=8.0, ncol=2, bbox_to_anchor=(0.5, -0.3))", 1),
    ("ax[0].legend(loc='upper left', fontsize=8.0)\n", "ax[0].legend(loc='upper left', fontsize=7.6)\n", 1),
    ("ax[1].set_xlabel('$x$'); ax[1].legend(loc='upper left', fontsize=8.0)", "ax[1].set_xlabel('$x$'); ax[1].legend(loc='upper left', fontsize=7.6)", 1),
    ("    ax[2].set_ylim(ax[2].get_ylim()[0], ax[2].get_ylim()[1] + 0.02)\n", "", 1),
    # ---- C
    ("label='linear ramp, duration $T^*$: above $B_D$, yet reverses'", "label='linear ramp of duration $T^*$ (above $B_D$, reverses)'", 1),
    ("a.annotate(r'$T^*$: $B_D(T^*)=B_2$', (T, B2), (T * 0.04, 0.45),", "a.annotate(r'$T^*$: $B_D(T^*)=B_2$', (T, B2), (2e-4, 1.25),", 1),
    ("a.legend(loc='lower left', fontsize=8.0)\n    b = ax[1]", "a.legend(loc='upper center', fontsize=8.0, ncol=2, bbox_to_anchor=(0.55, -0.22))\n    b = ax[1]", 1),
    ("fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))\n    tau = np.geomspace(1e-5, 0.6, 600)", "fig, ax = plt.subplots(1, 2, figsize=(7.8, 3.3))\n    tau = np.geomspace(1e-5, 0.6, 600)", 1),
    ("b.text(0.3, 1.6, 'admissible durations $T\\\\geq T^*$ (above curve)', fontsize=8.2, color=INK2)",
     "b.text(0.45, 1.3, 'admissible: $T\\\\geq T^*$', fontsize=8.6, color=INK2)", 1),
    # ---- D
    ("fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.9), gridspec_kw=dict(width_ratios=[1, 1.08, 1.08]))",
     "fig, ax = plt.subplots(1, 3, figsize=(7.8, 3.2), gridspec_kw=dict(width_ratios=[1.15, 1.15, 0.95]))", 1),
    ("ax[0].text(3e-4, np.pi ** 2 / 4 - 0.75, r'proved weak limit $\\pi^2/4$ (Thm 2); no value below: Conj. 1', fontsize=8.2)",
     "ax[0].text(2e-4, np.pi ** 2 / 4 - 1.05, r'$\\pi^2/4$: proved weak limit', fontsize=8.2)", 1),
    ("ax[0].text(3e-4, 4.15, 'proved near-insulation limit 4 (Thm 3)', fontsize=8.2)",
     "ax[0].text(2e-4, 4.25, '4: proved near-insul. limit', fontsize=8.2)", 1),
    ("title(ax[0], '(a) collapse, all $(B_1,t_s)$ sampled')", "title(ax[0], '(a) computed, nine $(B_1,t_s)$')", 1),
    ("title(ax[1], '(b) $T^*/\\\\tau^*_{\\\\rm inst}$ at $t_s=0.1$')", "title(ax[1], '(b) numerical map, $t_s=0.1$')", 1),
    ("title(ax[2], '(c) asymptotic laws within 10%, $t_s=0.1$')", "title(ax[2], '(c) laws within 10% (numerical)')", 1),
    ("ax[2].text(3, 0.45, 'intermediate:\\nexact $T^*$\\nneeded', fontsize=8.0, color=INK)", "ax[2].text(2.0, 0.5, 'exact $T^*$\\nneeded', fontsize=8.0, color=INK)", 1),
    # ---- E: two rows
    ("fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.9))\n    sep = lp['finite_separate']",
     "fig = plt.figure(figsize=(7.8, 6.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15])\n    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]\n    sep = lp['finite_separate']", 1),
    ("title(ax[0], '(a) numerical convergence to $T^*$'); ax[0].legend(fontsize=8.0, loc='lower left')",
     "title(ax[0], '(a) numerical convergence to $T^*$'); ax[0].legend(fontsize=7.6, loc='upper right')", 1),
    ("ax[1].set_xlim(300, 2400); ax[1].set_ylim(1e-12, 1e-4)", "ax[1].set_xlim(300, 2400); ax[1].set_ylim(1e-12, 1e-1)", 1),
    ("title(ax[1], '(b) FV: non-monotone residue'); ax[1].legend(fontsize=8.0, loc='lower left')",
     "title(ax[1], '(b) FV: non-monotone residue'); ax[1].legend(fontsize=7.6, loc='upper right')", 1),
    ("ax[1].text(420, DELTA_THETA * 1.4, r'tolerance $\\delta_\\theta$'", "ax[1].text(320, DELTA_THETA * 0.08, r'tolerance $\\delta_\\theta$'", 1),
    ("title(ax[2], '(c) residuals (not optimality certificates)'); ax[2].legend(fontsize=8.0, loc='upper center', bbox_to_anchor=(0.35, -0.2), ncol=2, frameon=False)",
     "title(ax[2], '(c) residuals of finest-mesh solutions (not optimality certificates)'); ax[2].legend(fontsize=8.0, loc='center left', bbox_to_anchor=(1.01, 0.5))", 1),
    # ---- F: two rows
    ("fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.9))\n    c = lp['finite']['case']",
     "fig = plt.figure(figsize=(7.8, 6.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15])\n    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]\n    c = lp['finite']['case']", 1),
    ("title(ax[1], '(b) rate bound, $\\\\lambda=1$'); ax[1].legend(fontsize=8.0)", "title(ax[1], '(b) rate bound, $\\\\lambda=1$'); ax[1].legend(fontsize=8.0, loc='upper right')", 1),
    ("title(ax[2], '(c) gaps: finest mesh and estimate'); ax[2].legend(fontsize=8.0, loc='upper right')",
     "title(ax[2], '(c) gaps: finest mesh and Richardson estimate'); ax[2].legend(fontsize=8.0, loc='lower right')", 1),
    # ---- G
    ("fig, ax = plt.subplots(1, 3, figsize=(7.8, 3.0), gridspec_kw=dict(width_ratios=[1.35, 1, 1]))",
     "fig, ax = plt.subplots(1, 3, figsize=(7.8, 3.3), gridspec_kw=dict(width_ratios=[1.35, 1, 1]))", 1),
    ("ax[0].set_xticklabels(['cand.\\nnominal', 'cand.\\nrobust', 'sqrt', 'exp', 'cos', 'lin'], fontsize=8.0)",
     "ax[0].set_xticklabels(['cand.\\nnom.', 'cand.\\nfrozen', 'sqrt', 'exp', 'cos', 'lin'], fontsize=8.0)", 1),
    ("title(ax[0], '(a) fresh samples (left 5 mm, right 10 mm)')", "title(ax[0], '(a) rebound (left 5, right 10 mm)')", 1),
    ("ax[1 + j].set_xlabel('transition duration (s)'); ax[1 + j].set_ylabel('observed failures, rebound $>0.1$ K (%)')",
     "ax[1 + j].set_xlabel('median duration (s)'); ax[1 + j].set_ylabel('failures, rebound $>0.1$ K (%)' if j == 0 else '')", 1),
    ("title(ax[1 + j], '(%s) %s: observed rate, bar to 95%% CP bound' % ('bc'[j], key.replace('mm', ' mm')))",
     "title(ax[1 + j], '(%s) %s' % ('bc'[j], key.replace('mm', ' mm')))", 1),
    ("    ax[2].legend(handles=hs, fontsize=8.0, loc='upper right')\n    fig.tight_layout(); save(fig, 'figG_uncertainty')",
     "    hs.append(Line2D([], [], marker='_', ms=10, ls='-', color=INK2, label='bar: 95% CP upper bound'))\n    fig.tight_layout(rect=(0, 0.16, 1, 1)); fig.legend(handles=hs, fontsize=8.0, loc='lower center', ncol=4, bbox_to_anchor=(0.5, 0.0))\n    save(fig, 'figG_uncertainty')", 1),
    # ---- Fam
    ("ax[0].set_xticks(xb); ax[0].set_xticklabels(['sqrt', 'lin', 'exp', 'cos'])", "ax[0].set_xticks(xb); ax[0].set_xticklabels(['sqrt', 'lin', 'exp', 'cos'], rotation=60)", 1),
    ("ax[1].set_ylim(0.8, 80)", "ax[1].set_ylim(0.8, 600)", 1),
    ("title(ax[1], '(b) finite amplitude: no shape reaches $T^*$'); ax[1].legend(fontsize=8.0, ncol=3, loc='upper left')",
     "title(ax[1], '(b) finite amplitude: no shape reaches $T^*$'); ax[1].legend(fontsize=7.6, ncol=3, loc='upper left', columnspacing=0.8, handletextpad=0.2)", 1),
    ("fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.9), gridspec_kw=dict(width_ratios=[0.8, 1.6, 1.0]))",
     "fig, ax = plt.subplots(1, 3, figsize=(7.8, 3.3), gridspec_kw=dict(width_ratios=[0.8, 1.6, 1.0]))", 1),
    # ---- Rate: plain tick labels
    ("ax[0].set_xlabel(r'$\\lambda=R\\,T^*/\\Delta$'); ax[0].set_ylabel(r'$T_R/T^*$'); ax[0].set_ylim(0.9, 6)",
     "ax[0].set_xlabel(r'$\\lambda=R\\,T^*/\\Delta$'); ax[0].set_ylabel(r'$T_R/T^*$'); ax[0].set_ylim(0.9, 6)\n    from matplotlib.ticker import FixedLocator as _FL, NullLocator as _NL, FixedFormatter as _FF\n    ax[0].yaxis.set_major_locator(_FL([1, 2, 3, 4, 6])); ax[0].yaxis.set_major_formatter(_FF(['1', '2', '3', '4', '6'])); ax[0].yaxis.set_minor_locator(_NL())", 1),
    # ---- Demo
    ("fig, ax = plt.subplots(2, 3, figsize=(7.8, 5.2))", "fig, ax = plt.subplots(2, 3, figsize=(7.8, 6.6))", 1),
    ("a2.set_ylabel('$T^*$ (s)', color=FAM['optimal'])", "a2.set_ylabel('$t^*_{\\\\min}$ (s)', color=FAM['optimal'])", 1),
    ("title(a, '(a) PLA: rebound and $T^*$ vs thickness')", "title(a, '(a) PLA vs thickness')", 1),
    ("title(a, '(%s) PLA %d mm, all lasting %.0f s' % ('bc'[j], mm, TR)); a.legend(fontsize=8.0, loc='lower left', ncol=2)\n        a.set_ylim(a.get_ylim()[0] - 2.5, a.get_ylim()[1])",
     "title(a, '(%s) PLA %d mm, %.0f s' % ('bc'[j], mm, TR)); a.legend(fontsize=7.4, loc='lower left', ncol=1)\n        a.set_ylim(a.get_ylim()[0] - 7.5, a.get_ylim()[1])", 1),
    ("a.set_yscale('log'); a.set_xticks(x); a.set_xticklabels(labs); a.set_ylabel('strict minimum duration (s)')",
     "a.set_yscale('log'); a.set_ylim(150, 2e4); a.set_xticks(x); a.set_xticklabels(labs, rotation=60); a.set_ylabel('strict minimum duration (s)')", 1),
    ("title(a, '(d) PLA, strict criterion, same limiter')", "title(a, '(d) PLA, strict criterion')", 1),
    ("('linear_at_TR', FAM['linear'], '-', 1.0, 'linear, %.0f s' % st['near_optimal']['T'])", "('linear_at_TR', FAM['linear'], '-', 1.0, 'linear, %.1f s' % st['near_optimal']['T'])", 1),
    ("title(a, '(e) steel: realized $h$ ($R_h=1000$)')", "title(a, '(e) steel: realized $h$')", 1),
    ("a.set_xlim(0, 1.15 * st['linear']['T']); a.set_xlabel('time after transition start (s)'); a.legend(fontsize=8.0, loc='center right' if key == 'temp' else 'best')",
     "a.set_xlim(0, 1.15 * st['linear']['T']); a.set_xlabel('time after transition start (s)')\n        if key == 'sched':\n            a.legend(fontsize=7.4, loc='center', bbox_to_anchor=(0.6, 0.5))", 1),
]
for old, new, n in POST:
    c = s.count(old)
    assert c == n, (old, c)
    s = s.replace(old, new)
POST2 = [
    ("    b.legend(loc='upper right')\n", "    b.legend(loc='lower right')\n", 1),
    ("b.text(1.45, 0.5, 'constraint", "b.text(1.45, 0.62, 'constraint", 1),
    ("ax[0].legend(loc='upper left', fontsize=7.6)\n", "ax[0].legend(loc='upper center', fontsize=7.6, ncol=2, bbox_to_anchor=(0.5, -0.3))\n", 1),
    ("ax[1].set_xlabel('$x$'); ax[1].legend(loc='upper left', fontsize=7.6)", "ax[1].set_xlabel('$x$'); ax[1].legend(loc='upper center', fontsize=7.6, ncol=2, bbox_to_anchor=(0.5, -0.3))", 1),
    ("bbox_to_anchor=(0.55, -0.22))\n    b = ax[1]", "bbox_to_anchor=(0.55, -0.3))\n    b = ax[1]", 1),
    ("b.text(0.25, 3e-3, 'no reversal-free", "b.text(0.45, 1.5e-3, 'no reversal-free", 1),
    ("ax[0].legend(fontsize=7.6, loc='upper right')", "ax[0].legend(fontsize=7.6, loc='upper center', ncol=2, bbox_to_anchor=(0.5, -0.3))", 1),
    ("ax[1].set_ylim(1e-12, 1e-1)", "ax[1].set_ylim(1e-12, 1e-4)", 1),
    ("ax[1].text(320, DELTA_THETA * 0.08, r'tolerance", "ax[1].text(420, DELTA_THETA * 1.4, r'tolerance", 1),
    ("ax[1].legend(fontsize=7.6, loc='upper right')", "ax[1].legend(fontsize=7.6, loc='upper center', ncol=1, bbox_to_anchor=(0.5, -0.3))", 1),
    ("ax[2].legend(fontsize=8.0, loc='center left', bbox_to_anchor=(1.01, 0.5))", "ax[2].legend(fontsize=8.0, loc='upper center', ncol=2, bbox_to_anchor=(0.5, -0.17))", 1),
    ("fig = plt.figure(figsize=(7.8, 6.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15])\n    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]\n    sep",
     "fig = plt.figure(figsize=(7.8, 8.2)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], hspace=0.75)\n    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]\n    sep", 1),
]
for old, new, n in POST2:
    c = s.count(old)
    assert c == n, (old, c)
    s = s.replace(old, new)
POST3 = [
    ("    b.legend(loc='lower right')\n", "    b.legend(loc='upper center', ncol=2, bbox_to_anchor=(0.5, -0.22))\n", 1),
    ("ax[0].legend(loc='upper center', fontsize=7.6, ncol=2, bbox_to_anchor=(0.5, -0.3))\n", "ax[0].legend(loc='upper center', fontsize=7.6, ncol=2, bbox_to_anchor=(0.5, -0.4))\n", 1),
    ("ax[1].legend(loc='upper center', fontsize=7.6, ncol=2, bbox_to_anchor=(0.5, -0.3))", "ax[1].legend(loc='upper center', fontsize=7.6, ncol=2, bbox_to_anchor=(0.5, -0.4))", 1),
    ("bbox_to_anchor=(0.5, -0.3))\n    ax[2].set_ylim", "bbox_to_anchor=(0.5, -0.4))\n    ax[2].set_ylim", 0),
    ("b.text(0.45, 1.5e-3, 'no reversal-free\\nschedule exists', fontsize=8.4, color='#a23b3b')", "b.text(0.42, 1.3e-4, 'no reversal-free schedule', fontsize=7.8, color='#a23b3b')", 1),
]
for old, new, n in POST3:
    c = s.count(old)
    assert c == n, (old, c)
    s = s.replace(old, new)
s = s.replace("ax[2].legend(handles=[l1, l2, l3, l4], loc='upper center', fontsize=8.0, ncol=2, bbox_to_anchor=(0.5, -0.3))", "ax[2].legend(handles=[l1, l2, l3, l4], loc='upper center', fontsize=8.0, ncol=2, bbox_to_anchor=(0.5, -0.47))")
s = s.replace("b.text(0.42, 1.3e-4, 'no reversal-free schedule', fontsize=7.8, color='#a23b3b')", "b.text(0.45, 1.3e-4, 'infeasible: $T<T^*$', fontsize=7.8, color='#a23b3b')")
s = '"""GENERATED by make_figs_final.py from phase4_amm/figs_amm.py -- do not edit."""\nimport sys, os\nsys.path.insert(0, %r)\n' % os.path.join(WORK, 'phase4_amm') + s
open(OUT, 'w').write(s)
print('wrote', OUT)
if len(sys.argv) > 1 and sys.argv[1] == '--write-only':
    sys.exit(0)
subprocess.run([sys.executable, OUT] + sys.argv[1:], cwd=os.path.join(WORK, 'phase4_amm'), check=True)
