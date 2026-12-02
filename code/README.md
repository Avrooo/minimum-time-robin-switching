# Switching-Robin extension: characteristic times tau*, tau_c

New code for the extension study; the original manuscript and its repository are untouched.

- `switchrobin.py`  Volterra/half-line route (tau < 5e-3) + two-stage eigen-series route; tau*, tau_c; asymptotic predictions
- `fv.py`           independent cell-centred finite-volume solver (no series, roots or kernels)
- `experiments.py`  pre-registered tests: `python3 experiments.py [small] [neumann] [fv]`
- `analysis2.py`    post-hoc analyses: `python3 analysis2.py ext maps scan trunc flux`
- `figures.py`      Figures 1-5 into ../figures
Results (JSON) are in ../results; acceptance criteria frozen in ../PREREGISTRATION.md.
Python 3.13, NumPy 2.5.3, SciPy 1.18.1, Matplotlib 3.11.2.
