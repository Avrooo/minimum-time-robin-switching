# Reproducibility

Every script writes JSON to the `results/` folder of its own stage. The figure, table and audit scripts read only those files. The archived JSON files are the ones used in the manuscript. Re-running a script overwrites its file, so use `git diff` or `git stash` to compare against the archive.

Stages import each other through relative paths:
- `phase2_switching` imports `../code`;
- `phase3_revision` imports `../code` and `../phase2_switching`;
- `phase4_amm` imports those as well.

Run each script from its own folder and keep the folder names unchanged.

CPU times are on two cores.

## 1. Exact minimum time and theory checks: `phase2_switching/`

| Command | Output | Manuscript |
|---|---|---|
| `python exp_exact.py` | `results/exact.json` | §5.3 (two representations agree to 2×10⁻¹³; weak-law exponents; near-insulation law), Fig. 4, Supplementary Table S2 |
| `python exp_fv.py fam` | `results/families.json` | §6.1, Fig. 8, Supplementary Table S3; FV hold drift and compressed optimum in §5.3 |
| `python exp_fv.py dep` | `results/depression.json` | §6.1, Fig. 8c, Supplementary Table S4 |
| `python exp_fv.py rate` and `python exp_fv.py rateweak` | `results/rate.json`, `results/rate_weak.json` | §5.4, Table 4, Fig. 5 |
| `python exp_fv.py comp` | `results/competitors.json` | §5.4 (one-parameter competitors, e.g. 1.78 vs 1.42 $T^*$ at $\lambda=1$) |
| `python figures_switching.py` | `results/speed_limit_sweep.json` (and the phase-2 report figures) | Fig. 4a sweep |

`PREREGISTRATION_SWITCHING.md` holds the acceptance criteria, frozen before these runs, and the two disclosed later changes (start-up layer, slope tolerance). The outcomes are in Supplementary Table S1.

## 2. Zero-tolerance audit: `phase3_revision/`

| Command | Output | Manuscript |
|---|---|---|
| `python audit.py && python audit2.py` | `results/audit.json` (`audit2.py` adds the hold drift and the post-hold checks) | §5.3 (11 of 13 runs with isolated negative rates; cumulative decrease ≤ 5.9×10⁻⁷), Supplementary Table S6 |

`pla.py`, `pla_mc2.py`, `figures_pla.py` and `gen_tables.py` are an earlier PLA study. Its actuator model was later found to violate the local rate bound. It is kept unchanged and is **not** used in the manuscript (Supplementary Section S10).

## 3. Final computations: `phase4_amm/`

| Step | Command | Output | Manuscript | CPU |
|---|---|---|---|---|
| 1 | `python replay_rate.py` | `results/replay_rate.json` | §5.4 (93 Robin replays), Fig. 6b, Supplementary Table S7 | ~3 min |
| 2 | `python pla_amm.py nominal` | `results/pla_nominal.json` | §6.3, Tables 5–6, Fig. 9a–d, Supplementary Table S11 | ~3 min |
| 3 | `python pla_amm.py derive` | `results/pla_conservative.json` (design set, seed 7) | §6.4, Supplementary Table S12 | ~30 min |
| 4 | `python pla_amm.py validate` | `results/pla_validation.json` (1000 fresh samples, seed 20261201, plus 16 corners) | §6.4, Table 7, Fig. 10 | ~15 min |
| 5 | `python steel_amm.py` | `results/steel.json` | §6.2, Fig. 9e–f | <1 min |
| 6 | `python bench.py lp` | `results/bench_lp.json` | §5.3, Table 3a, Figs 6–7, Supplementary Table S8 | ~25 min |
| 7 | `python bench.py nlp` | `results/bench_nlp.json` | §5.4, Table 3b, Fig. 7, Supplementary Tables S9–S10 | ~30 min |
| 8 | `python reconcile.py`, then `mv results/reconcile.json results/reconcile_partial.json`, then `python reconcile_weak.py` | `results/reconcile.json`; `reconcile_weak.py` completes the two weak cases, where only the decrease at the archived duration is meaningful | §6.1 (re-evaluation under $\delta_\theta$), Supplementary Table S5 | ~30 min |

The `*.log` files are the console output of the archived runs.

## 4. Figures and manuscript: `manuscript/`

| Command | Output |
|---|---|
| `python manuscript/figscripts/make_figs_final.py all` (from the repository root) | `manuscript/figures/fig*.{pdf,png}`: all ten figures. The regime map is cached in `phase4_amm/results/regime_map.json`. |
| `python manuscript/audit/key_numbers.py` | `manuscript/audit/key_numbers.json`: every number quoted in the Abstract, Section 5–6 text and Conclusions, recomputed from the JSON above. |
| `cd manuscript && pdflatex AMM_FINAL_MANUSCRIPT && bibtex AMM_FINAL_MANUSCRIPT && pdflatex AMM_FINAL_MANUSCRIPT && pdflatex AMM_FINAL_MANUSCRIPT` | Manuscript PDF. |
| `cd manuscript/supplement && pdflatex AMM_SUPPLEMENTARY_MATERIAL && pdflatex AMM_SUPPLEMENTARY_MATERIAL` | Supplementary Material PDF. |
| `python manuscript/audit/consistency_audit.py` | `manuscript/audit/CONSISTENCY_AUDIT.md`. It checks 30 recomputed quantities and 35 printed strings, forbidden phrases, citations and undefined references, and should print `Result: PASS`. |

## Determinism

- Every computation is deterministic except the parameter sampling, which uses fixed seeds: 7 for the design set and 20261201 for the validation set.
- The LP results depend on HiGHS through SciPy 1.18.1. Other versions may change iteration counts and the last digits of the residuals, not the reported minimum times.
- Supplementary Table S13 records values from an earlier internal computation whose inputs were not available. They are **not** reproducible from this repository and are not used in the manuscript.
