# Reproducibility archive: minimum-time convection switching (AMM revision)

This archive reproduces every number, table and figure in the manuscript *Minimum-time convection switching without surface-temperature reversal: exact speed limit, optimal schedule and numerical optimal-control verification* and its Supplementary Material.

All earlier work is kept unchanged, including failed runs and superseded results:
- `code/`: dossier I.
- `phase2_switching/`: theory verification, families, rate-limited candidate, the archived failed first family run, and the pre-registration.
- `phase3_revision/`: strict audit, earlier PLA study (superseded actuator model).

New work is in `phase4_amm/`.

## Environment
Python 3, NumPy 2.5, SciPy 1.18 (HiGHS LP solver and SLSQP), Matplotlib 3.11, pdfLaTeX, pandoc. No other dependencies. `environment.txt` lists the exact versions used.

## Run order (phase4_amm/)
| Step | Command | Output | Used in | CPU time (2 cores) |
|---|---|---|---|---|
| 1 | `python replay_rate.py` | `results/replay_rate.json` | §7.6 (replay), Fig. 7b, Table S3 | ~3 min |
| 2 | `python pla_amm.py nominal` | `results/pla_nominal.json` | §9.3, Tables 9–10, Fig. 9, Table S5 | ~3 min |
| 3 | `python pla_amm.py derive` | `results/pla_conservative.json` (frozen schedules, design set seed 7) | §9.4, Table S6 | ~30 min |
| 4 | `python pla_amm.py validate` | `results/pla_validation.json` (fresh set seed 20261201 + 16 corners) | §9.4, Table 11, Fig. 10 | ~15 min |
| 5 | `python steel_amm.py` | `results/steel.json` | §9.2, Fig. 9 | <1 min |
| 6 | `python bench.py lp` | `results/bench_lp.json` | §8, Table 7, Figs 7–8 | ~25 min |
| 7 | `python bench.py nlp` | `results/bench_nlp.json` | §8, Table 8, Figs 7–8, Table S4 | ~30 min |
| 8 | `python reconcile.py` | `results/reconcile.json` | §7.4, Table S1 | ~30 min |
| 9 | `python figs_amm.py all` | `figures/fig*.{pdf,png}` | all figures | ~3 min (regime map cached in `results/regime_map.json`) |
| 10 | `cd ../manuscript_amm && ./build.sh` | manuscript PDF/DOCX, supplement | — | <1 min |

The manuscript text is assembled by `manuscript_amm/fill.py` directly from the JSON results. No number in the computed sections is typed by hand. `filled_values.json` records the inserted scalars.

## Key modules
- `common.py`: the unified tolerance `DELTA_THETA = 4.5e-6`, the exact slew-rate limiter `slew_limit`, the local-rate check and the strict audit.
- `ocp.py`: independent optimal-control benchmark.
  - Backward-Euler finite-volume discretisation.
  - Condensed linear-programming transcription with the boundary flux as control (`lp_condensed`, `lp_min_time_c`).
  - A sparse simultaneous LP (`lp_feasible`), kept for the record. It fails with HiGHS status 4 and is not used for results.
  - Rate-bounded single-shooting NLP (`ShootingNLP`, SLSQP).
- `pla_amm.py`: PLA demonstrations with the limiter, local-rate verification, the design-set derivation of frozen schedules, and fresh-sample validation.
- `figs_amm.py`: figures A–G plus the consolidated family, rate and engineering-demonstration figures.

## Deviations and known limitations (also stated in the manuscript)
- **Earlier actuator model.** The v2 formulation `max(c, h1-Rt, h2)` (phase3_revision) violated the local rate bound for the slow-actuator cosine ramp, with a worst local rate of −1.093 R. It is superseded here and archived unchanged.
- **Sparse simultaneous LP.** It hit HiGHS numerical difficulties and was replaced by the condensed elimination.
- **NLP optimality.** The NLP results are local optima from seven starts. Global optimality is not claimed.
- **Uncertainty robustness.** Robustness is sampled (Clopper–Pearson bounds), not guaranteed.
- **Experiments.** None were performed. A proposed protocol is in Supplementary §S1.
