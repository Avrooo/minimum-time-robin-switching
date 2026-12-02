"""Final internal consistency audit (read-only).

1. Every number quoted in the Highlights, Abstract and Conclusions (and the key engineering numbers in the
   body) is recomputed from key_numbers.json (itself derived from the archived JSON results) and compared
   with the value printed in the manuscript, after rounding to the printed precision.
2. Every printed number is checked to occur in the assembled LaTeX source.
3. Citations: every \\cite key is in references.bib and every bib entry is cited.
4. Cross-references: no undefined references in the LaTeX log.
Writes CONSISTENCY_AUDIT.md next to this script; exits non-zero on any failure.
"""
import json, os, re, sys

A = os.path.dirname(os.path.abspath(__file__))
M = os.path.join(A, '..')
K = json.load(open(os.path.join(A, 'key_numbers.json')))
TEX = open(os.path.join(M, 'AMM_FINAL_MANUSCRIPT.tex')).read()
ABS = open(os.path.join(M, 'abstract.tex')).read()
CON = TEX[TEX.index(r'\section{Conclusions}'):TEX.index(r'\section*{Declaration of competing interest}')]

lp = K['lp']; nonweak = [k for k in lp if k != 'weak']
nlp = {k: v for k, v in K['nlp_extrap_gap_pct'].items() if 'norate' not in k}
fam_max, fam_min = K['family_max_ratio'][0], K['family_min_ratio'][0]
red = [K['PLA5mm_R2_strict']['reduction_pct'], K['PLA10mm_R2_strict']['reduction_pct'], K['steel']['reduction_pct']]
r5, r10 = K['robust_5mm'], K['robust_10mm']
frozen = ['near_optimal', 'sqrt', 'exponential', 'cosine', 'linear']
rates = [r[s]['rate_pct'] for r in (r5, r10) for s in frozen]

# (label, value from data, printed string, where, check)
CHECKS = [
    ('max |Richardson LP gap|, four non-weak regimes (%)', max(abs(lp[k]['gap_richardson_pct']) for k in nonweak), '0.03', 'abstract,conclusions', 'le'),
    ('weak LP Richardson gap (%)', lp['weak']['gap_richardson_pct'], '-1.30', 'abstract,conclusions', 'round2'),
    ('min finest-mesh LP gap, all regimes (%)', min(lp[k]['finest_gap_pct'] for k in lp), '-1.45', 'abstract', 'round2'),
    ('max finest-mesh LP gap, all regimes (%)', max(lp[k]['finest_gap_pct'] for k in lp), '+1.17', 'abstract', 'round2'),
    ('PLA 10 mm LP replay decrease > delta_theta', lp['PLA_10mm']['finest_fv_replay_decrease'], '7.6e-05>4.5e-06', 'abstract (qualitative)', 'gt_tol'),
    ('max |NLP Richardson gap| (%)', max(abs(v['extrapolated']) for v in nlp.values()), '0.7', 'conclusions', 'le'),
    ('smallest strict reduction vs best standard ramp (%) [steel]', min(red), '23.7', 'abstract,conclusions', 'round1'),
    ('largest strict reduction vs best standard ramp (%) [PLA B]', max(red), '48.6', 'abstract,conclusions', 'round1'),
    ('PLA A strict reduction (%)', red[0], '27.4', 'conclusions', 'round1'),
    ('candidate frozen failure rate, plate A (%)', r5['near_optimal']['rate_pct'], '0.3', 'abstract,conclusions', 'round1'),
    ('candidate frozen failure rate, plate B (%)', r10['near_optimal']['rate_pct'], '0.8', 'abstract,conclusions', 'round1'),
    ('min failure rate over all frozen schedules (%)', min(rates), '0.1', 'abstract,conclusions', 'round1'),
    ('max failure rate over all frozen schedules (%)', max(rates), '0.8', 'abstract,conclusions', 'round1'),
    ('fresh samples per plate', r5['near_optimal']['n'], '1000', 'conclusions', 'eq'),
    ('smallest family ratio T/T*', fam_min, '1.008', 'conclusions', 'round3'),
    ('largest family ratio T/T*', fam_max, '17.8', 'conclusions,body', 'round1'),
    ('weak LP observed order', lp['weak']['order'], '1.41', 'body', 'round2'),
    ('median-duration reduction, frozen candidate vs sqrt, A (%)', 100 * (1 - r5['near_optimal']['median_duration'] / r5['sqrt']['median_duration']), '13.9', 'body', 'round1'),
    ('median-duration reduction, frozen candidate vs sqrt, B (%)', 100 * (1 - r10['near_optimal']['median_duration'] / r10['sqrt']['median_duration']), '43.4', 'body', 'round1'),
    ('failures A: candidate vs sqrt', (r5['near_optimal']['failures'], r5['sqrt']['failures']), '(3, 3)', 'body', 'eq'),
    ('failures B: candidate vs sqrt', (r10['near_optimal']['failures'], r10['sqrt']['failures']), '(8, 3)', 'body', 'eq'),
    ('CP upper bound, candidate A (%)', r5['near_optimal']['cp_upper_pct'], '0.8', 'body', 'round1'),
    ('CP upper bound, candidate B (%)', r10['near_optimal']['cp_upper_pct'], '1.4', 'body', 'round1'),
    ('PLA A measurable reduction vs sqrt (%)', K['PLA5mm_R2_meas']['reduction_pct'], '3.9', 'body', 'round1'),
    ('PLA B measurable reduction (%)', K['PLA10mm_R2_meas']['reduction_pct'], '38.8', 'body', 'round1'),
    ('PLA A candidate excess over t*_min (%)', 100 * (K['PLA5mm_R2_strict']['candidate'] / K['PLA5mm_R2_Tstar_s'] - 1), '0.5', 'body', 'round1'),
    ('PLA B candidate excess over t*_min (%)', 100 * (K['PLA10mm_R2_strict']['candidate'] / K['PLA10mm_R2_Tstar_s'] - 1), '0.4', 'body', 'round1'),
    ('steel candidate duration (s)', K['steel']['candidate'], '20.2', 'body', 'round1'),
    ('steel best standard (exponential) duration (s)', K['steel']['best_T'], '26.5', 'body', 'round1'),
    ('steel t*_min (s)', K['steel']['Tstar_s'], '19.9', 'body', 'round1'),
]


def ok(v, s, how):
    if how == 'eq':
        return str(v).replace(' ', '') == s.replace(' ', '')
    if how == 'le':
        return v <= float(s) + 1e-12
    if how == 'gt_tol':
        a, b = s.split('>')
        return v > float(b) and abs(v - float(a)) / float(a) < 0.01
    nd = int(how[-1])
    return ('%+.*f' % (nd, v) if s.startswith('+') else '%.*f' % (nd, v)) == s


rows, bad = [], 0
for lab, v, s, where, how in CHECKS:
    good = ok(v, s, how)
    bad += not good
    vs = str(v) if not isinstance(v, float) else '%.6g' % v
    rows.append('| %s | %s | %s | %s | %s |' % (lab, vs, s, where, 'OK' if good else 'MISMATCH'))

# printed strings present in the sources where they are claimed
PRESENCE = [('abstract', ABS, ['0.03\\%', '$-1.30$\\%', '23.7--48.6\\%', '0.3\\% and 0.8\\%', '0.1--0.8\\%', '10~mm']),
            ('body (Section 5)', TEX, ['$-1.45$\\%', '$+1.17$\\%', 'observed order is 1.41', '$7.6\\times10^{-5}$', '1 of 165' if False else '164 converged', '0.7\\%']),
            ('body (Section 6)', TEX, ['13.9\\% and 43.4\\%', '(0.3\\%)', '(0.8\\%)', '0.8\\% and 1.4\\%', '3.9\\% shorter', '38.8\\% shorter', '0.5\\% and 0.4\\%', '20.2~s', '26.5~s', '19.9$~s', '27.4\\% and 48.6\\%', '17.8']),
            ('conclusions', CON, ['0.03\\%', '$-1.30$\\%', '0.7\\%', '1.008', '17.8', '27.4\\%', '48.6\\%', '23.7\\%', '0.3\\% and 0.8\\%', '0.1--0.8\\%', '1000'])]
pres = []
for name, src, toks in PRESENCE:
    for t in toks:
        f = t in src
        bad += not f
        pres.append('| %s | `%s` | %s |' % (name, t, 'present' if f else 'MISSING'))

# forbidden phrases
FORBID = ['fold', 'times faster', 'first ever', 'unprecedented', 'groundbreaking', 'revolutionary', 'remarkable',
          'comprehensive framework', 'closed-form', 'never exactly monotone', 'experimentally validated', 'validated experimentally']
low = (TEX + ABS).lower()
forb = []
for w in FORBID:
    n = len(re.findall(r'\b' + re.escape(w) + r'\b', low))
    forb.append('| `%s` | %d |' % (w, n))
    bad += n > 0 and w not in ('fold',)  # 'fold' checked separately below
nfold = len(re.findall(r'\d-fold|\bfold\b', low))
bad += nfold > 0

# citations
bib = open(os.path.join(M, 'references.bib')).read()
bkeys = set(re.findall(r'@\w+\{([^,]+),', bib))
ckeys = set(k.strip() for c in re.findall(r'\\cite[tp]?\{([^}]+)\}', TEX) for k in c.split(','))
missing, uncited = sorted(ckeys - bkeys), sorted(bkeys - ckeys)
bad += len(missing) + len(uncited)

# log
logf = os.path.join(M, 'AMM_FINAL_MANUSCRIPT.log')
log = open(logf).read() if os.path.exists(logf) else ''
undef = len(re.findall(r'undefined', log))
bad += undef

rep = ['# Final internal consistency audit', '',
       'Generated by `audit/consistency_audit.py` from `audit/key_numbers.json` (derived from the archived result files by `audit/key_numbers.py`).', '',
       '## Quoted numbers recomputed from the archived results', '', '| Quantity | From data | Printed | Where | Check |', '|---|---|---|---|---|'] + rows + \
      ['', '## Printed strings present where claimed', '', '| Section | String | Status |', '|---|---|---|'] + pres + \
      ['', '## Phrases that must not occur', '', '| Phrase | Count |', '|---|---|'] + forb + ['| `N-fold` / `fold` | %d |' % nfold] + \
      ['', '## Citations', '', '- Keys cited but not in references.bib: %s' % (missing or 'none'), '- Entries in references.bib not cited: %s' % (uncited or 'none'),
       '- Cited keys: %d; bibliography entries: %d' % (len(ckeys), len(bkeys)), '',
       '## LaTeX', '', '- Undefined references or citations in the final log: %d' % undef, '',
       '**Result: %s**' % ('PASS' if bad == 0 else 'FAIL (%d problems)' % bad)]
open(os.path.join(M, 'audit', 'CONSISTENCY_AUDIT.md'), 'w').write('\n'.join(rep) + '\n')
print('\n'.join(rep))
sys.exit(1 if bad else 0)
