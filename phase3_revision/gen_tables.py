"""LaTeX tables (manuscript v2 Section 8 and supplementary comparison tables) generated from the result files."""
import os, json
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, 'results')
d = json.load(open(os.path.join(R, 'pla.json')))
mc2 = json.load(open(os.path.join(R, 'pla_mc2.json')))
DH = 37.0
SP = ['5mm', '10mm']


def rl(T, Rh):
    return max(T, DH / Rh)


def tab_spec():
    o5, o10 = d['5mm'], d['10mm']
    rows = [('Thickness $L$ (one-sided, $\\ell=L$)', '5 mm', '10 mm'),
            ('Conduction time $\\ell^2/\\alpha$', '%.0f s' % o5['tsc'], '%.0f s' % o10['tsc']),
            ('$B_1=h_1\\ell/k$, $B_2=h_2\\ell/k$', '%.2f, %.3f' % (o5['B1'], o5['B2']), '%.2f, %.3f' % (o10['B1'], o10['B2'])),
            ('Dimensionless $t_s$', '%.3f' % o5['ts'], '%.4f' % o10['ts']),
            ('Abrupt switch: rebound', '%.2f K' % o5['rebound_inst'], '%.2f K' % o10['rebound_inst']),
            ('Abrupt switch: time of peak $t^*_{\\rm inst}$', '%.1f s' % o5['tinst_s'], '%.1f s' % o10['tinst_s']),
            ('Abrupt switch: recovery time $t_{c,\\rm inst}$', '%.0f s' % o5['tc_s'], '%.0f s' % o10['tc_s']),
            ('Exact limit $T^*$ (no rate limit)', '%.1f s' % o5['Tstar_s'], '%.1f s' % o10['Tstar_s']),
            ('$T^*/t^*_{\\rm inst}$', '%.2f' % (o5['Tstar_s'] / o5['tinst_s']), '%.2f' % (o10['Tstar_s'] / o10['tinst_s']))]
    s = ['\\begin{tabular}{lrr}\\toprule', 'Quantity & Specimen A & Specimen B\\\\\\midrule']
    s += ['%s & %s & %s\\\\' % r for r in rows]
    s += ['\\bottomrule\\end{tabular}']
    return '\n'.join(s)


def tab_cmp():
    names = [('near_optimal', 'near-optimal candidate'), ('sqrt', 'square root'), ('exponential', 'exponential ($k=3$)'),
             ('cosine', 'cosine'), ('linear', 'linear')]
    s = ['\\begin{tabular}{lrrrrrrrr}\\toprule',
         ' & \\multicolumn{4}{c}{Specimen A (5 mm)} & \\multicolumn{4}{c}{Specimen B (10 mm)}\\\\',
         '\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}',
         'Rate limit $R$ & \\multicolumn{2}{c}{2} & \\multicolumn{2}{c}{0.1} & \\multicolumn{2}{c}{2} & \\multicolumn{2}{c}{0.1}\\\\',
         'Criterion & strict & 0.1 K & strict & 0.1 K & strict & 0.1 K & strict & 0.1 K\\\\\\midrule']
    s.append('exact limit $T^*$ & \\multicolumn{4}{c}{%.0f (no rate limit)} & \\multicolumn{4}{c}{%.0f (no rate limit)}\\\\'
             % (d['5mm']['Tstar_s'], d['10mm']['Tstar_s']))
    for key, lab in names:
        v = []
        for sp in SP:
            for Rh in (2, 0.1):
                F = d[sp]['families']['R=%g' % Rh][key]
                v += [rl(F['T_strict'], Rh), rl(F['T_measurable'], Rh)]
        s.append(lab + ' & ' + ' & '.join('%.0f' % x for x in v) + '\\\\')
    s += ['\\bottomrule\\end{tabular}']
    return '\n'.join(s)


def tab_robust():
    s = ['\\begin{tabular}{lrr}\\toprule', 'Quantity (200 samples) & Specimen A (5 mm) & Specimen B (10 mm)\\\\\\midrule']
    def q(key, f, p=(5, 50, 95), fmt='%.2f'):
        v = np.percentile([f(r) for r in d[key]['mc']], p); return ' / '.join(fmt % x for x in v)
    s.append('Abrupt-switch rebound, 5/50/95\\%% (K) & %s & %s\\\\' % (q('5mm', lambda r: r['rebound_inst']), q('10mm', lambda r: r['rebound_inst'])))
    s.append('Exact limit $T^*$, 5/50/95\\%% (s) & %s & %s\\\\' % (q('5mm', lambda r: r['Tstar_s'], fmt='%.0f'), q('10mm', lambda r: r['Tstar_s'], fmt='%.0f')))
    fr = lambda key, thr: 100 * np.mean([r['rebound_nominal_schedule'] > thr for r in d[key]['mc']])
    s.append('Nominal candidate: samples with rebound $>0.1$ K & %.0f\\%% & %.0f\\%%\\\\' % (fr('5mm', 0.1), fr('10mm', 0.1)))
    s.append('Nominal candidate: largest rebound (K) & %.2f & %.2f\\\\' % tuple(max(r['rebound_nominal_schedule'] for r in d[k]['mc']) for k in SP))
    s.append('Stretch factor needed, 50/95/100\\%% & %s & %s\\\\' % (q('5mm', lambda r: r['stretch_needed'], (50, 95, 100)), q('10mm', lambda r: r['stretch_needed'], (50, 95, 100))))
    s.append('\\midrule\\multicolumn{3}{l}{Conservative open-loop duration (rebound $\\le0.1$ K in every sample), s}\\\\')
    s.append('\\quad near-optimal candidate, stretched & %.0f & %.0f\\\\' % tuple(mc2[k]['near_opt_conservative_T'] for k in SP))
    for f, lab in [('exponential', 'exponential'), ('cosine', 'cosine'), ('linear', 'linear')]:
        s.append('\\quad %s & %.0f & %.0f\\\\' % (lab, rl(mc2['5mm']['conservative'][f], 2), rl(mc2['10mm']['conservative'][f], 2)))
    s.append('\\quad largest rebound on re-check, all four (K) & %.3f & %.3f\\\\' % tuple(
        max([mc2[k]['verify_near_opt_max_rebound']] + list(mc2[k]['verify_family_max_rebound'].values())) for k in SP))
    s += ['\\bottomrule\\end{tabular}']
    return '\n'.join(s)


def tab_rate():
    s = ['\\begin{tabular}{rrrrr}\\toprule', '$R$ (W m$^{-2}$K$^{-1}$s$^{-1}$) & A: $T_R$ (s) & A: $T_R/T^*$ & B: $T_R$ (s) & B: $T_R/T^*$\\\\\\midrule']
    for a, b in zip(d['5mm']['rate_sweep'], d['10mm']['rate_sweep']):
        s.append('%g & %.0f & %.3f & %.0f & %.3f\\\\' % (a['R'], a['T_R_s'], a['T_R_over_Tstar'], b['T_R_s'], b['T_R_over_Tstar']))
    s += ['\\bottomrule\\end{tabular}']
    return '\n'.join(s)


if __name__ == '__main__':
    out = os.path.join(H, 'tables'); os.makedirs(out, exist_ok=True)
    for n, f in [('tab_pla_spec', tab_spec), ('tab_pla_cmp', tab_cmp), ('tab_pla_robust', tab_robust), ('tab_pla_rate', tab_rate)]:
        open(os.path.join(out, n + '.tex'), 'w').write(f()); print(n); print(f())
