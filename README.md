# Exact minimum-time Robin boundary control of heat conduction under surface-temperature monotonicity constraints

Code, data, per-case results and validation scripts for the manuscript

> Sakib Shahrear Avro, *Exact Minimum-Time Robin Boundary Control of Heat Conduction under Surface-Temperature Monotonicity Constraints*, submitted to *Applied Mathematical Modelling* (2026).

## The problem in one paragraph

Abruptly lowering the convective (Robin) coefficient on a solid while heat is flowing through it reverses the surface temperature. The rebound of water-cooled steel is one example. For a slab, $u_t=u_{xx}$ with $u_x(1,t)+B(t)u(1,t)=0$, the paper asks how fast $B$ can be lowered from $B_1$ to $B_2$ without the surface temperature ever reversing.

**Theorem 1** gives the exact answer:
- every reversal-free schedule lies pointwise above the *hold coefficient* $B_D$, which keeps the surface temperature constant;
- the minimum duration $T^*$ is the root of $B_D(T^*)=B_2$;
- $\max(B_D,B_2)$ is the unique optimal schedule.

The repository computes $B_D$ and $T^*$ and verifies them with independent methods:
- two representations of $B_D$, spectral and Volterra;
- an independent finite-volume solver;
- a direct transcription of the minimum-time problem, solved as a sequence of LP feasibility problems (HiGHS);
- a rate-bounded multistart NLP (SLSQP).

It also reproduces the computational PLA and steel demonstrations and the uncertainty assessment.

**No physical experiment was performed.** All engineering results are model computations.

## Repository layout

| Folder | Content | Status |
|---|---|---|
| `code/` | Base solver for one switch of the Robin coefficient (`switchrobin.py`: characteristic times $\tau^*_{\rm inst}$, $\tau_{c,\rm inst}$; `fv.py`: finite-volume solver). Imported by every later stage. | used |
| `results/`, `figures/`, `PREREGISTRATION.md` | Results, figures and frozen acceptance criteria of that base study (Proposition 1). | archived |
| `phase2_switching/` | Theory verification. `optimal.py`: hold coefficient $B_D$ by two routes, $T^*$, weak and near-insulation laws, Abel shape constants, rate-limited law. `fv_sched.py`: FV solver for arbitrary $B(t)$ with a surface-hold mode. `exp_exact.py`, `exp_fv.py`: experiments. `PREREGISTRATION_SWITCHING.md`: frozen criteria and disclosed deviations. | used |
| `phase3_revision/` | Zero-tolerance audit of the optimal schedule (`audit.py`, used). Earlier PLA study with a superseded actuator model (`pla.py`, `pla_mc2.py`), kept unchanged for the record. | partly superseded |
| `phase4_amm/` | Final computations. `common.py`: tolerance $\delta_\theta=4.5\times10^{-6}$ and exact slew-rate limiter. `ocp.py`, `bench.py`: optimal-control benchmark. `replay_rate.py`: Robin replay of the rate-limited candidate. `reconcile.py`: slope vs cumulative-decrease criteria. `pla_amm.py`, `steel_amm.py`: demonstrations and uncertainty. `figs_amm.py`: figure code. Logs of every run are included. | used |
| `manuscript/` | LaTeX source of the manuscript and Supplementary Material, the final figures, `figscripts/make_figs_final.py`, and `audit/` (recomputes every quoted number from the JSON results and checks it against the text). | used |

Every result file is JSON and is read directly by the figure, table and audit scripts. No number in the manuscript tables was typed by hand.

## Requirements

Python 3.13 with NumPy 2.5.3, SciPy 1.18.1 (HiGHS and SLSQP) and Matplotlib 3.11.2. These are the versions used; `phase4_amm/environment.txt` lists them. Building the manuscript also needs pdfLaTeX with BibTeX.

```bash
pip install -r requirements.txt        # or: conda env create -f environment.yml
```

## Quick check (about 2 minutes)

```bash
python manuscript/audit/key_numbers.py          # recompute quoted numbers from the archived JSON
python manuscript/audit/consistency_audit.py    # compare them with the manuscript text -> "Result: PASS"
cd phase4_amm && python steel_amm.py            # re-runs the steel demonstration; identical to results/steel.json
```

## Full reproduction

See [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md) for the run order, CPU times, and the map from each script to each table and figure of the manuscript. A full rerun takes about 3–4 hours on two cores.

## Known limitations and disclosed deviations

These are also stated in the manuscript.

- **Discrete monotonicity.** Discrete solutions are monotone only up to the stated tolerance. Zero-tolerance monotonicity fails in 11 of 13 optimal-schedule runs at the level of $10^{-5}P$ in the rate (`phase3_revision/results/audit.json`).
- **Weak-switch transcription.** It is pre-asymptotic: observed order 1.41, extrapolated gap −1.30%.
- **PLA plate B (10 mm).** The independent replay of the transcribed schedule exceeds $\delta_\theta$ on the finest mesh.
- **NLP.** The results are local optima. One of 165 starts failed with an SLSQP line-search failure.
- **Sparse LP formulation** (`ocp.lp_feasible`). It failed with HiGHS status 4 ("numerical difficulties") and is kept but not used.
- **Earlier actuator model** (`phase3_revision`). It violated the local rate bound by up to 9.3% and was replaced by the exact limiter in `phase4_amm/common.py`.
- **First family run.** It stalled on saturation artefacts. Its console output is archived in `phase2_switching/results/families_run1_no_tolerance_PRINTED.txt`.
- **Uncertainty robustness** is sampled, not guaranteed. Every frozen schedule fails at the most adverse corner of the parameter box.

## License

MIT; see [`LICENSE`](LICENSE).

## Citation

If you use this code, please cite the paper (citation details will be added on publication) and this repository; see [`CITATION.cff`](CITATION.cff).
