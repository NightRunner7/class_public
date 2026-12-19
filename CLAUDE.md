# class_accDM (CLASS v3.3.0 fork for accelerated dark matter)

Standalone git repository (`software/class_accDM`, active branch `accDM_refactor`; deployed on kruk/Helios as `class_accDM_refactor`). Do not confuse with `software/class_accDM_pt`, which is inactive (CLASS-PT / BOSS full-shape was dropped 2026-12-08).

## Build & test locally

- Python env: `/opt/homebrew/Caskroom/miniforge/base/envs/accDM/bin/python` (Python 3.12).
- Build `libclass.a`, `class`, and `classy` (`--no-build-isolation` is required offline/in conda):
  ```bash
  PYTHON=/opt/homebrew/Caskroom/miniforge/base/envs/accDM/bin/python make -j4
  ```
- Regression suite (run after any C or `python/classy.pyx` edit):
  ```bash
  /opt/homebrew/Caskroom/miniforge/base/envs/accDM/bin/python -m pytest notebooks_test
  ```
  See `notebooks_test/README.md` for golden-file and study notebook conventions (`01_`–`04_` regression notebooks, `05_`+ numbered physics/numerical studies, shared helpers in `notebooks_test/accdm_nb.py`).

## Physics & numerical invariants

- **Exact Boltzmann hierarchy only:** no fluid approximation for the accDM daughter. Unborn daughter momentum bins are excluded from the evolver until birth (`live-daughter-bins` optimization).
- **Synchronous gauge only:** Newtonian gauge is unsupported for accDM.
- **Evolvers:** `rk` (`evolver = 0`) is the production default because daughter birth slaving writes into `y` inside `derivs`. `rkdp45` (`evolver = 2`) is opt-in only; `ndf15` (`evolver = 1`) must not be used with accDM.
- **Daughter grid & hierarchy defaults:** strategy-5 quadrature with born-fraction node placement (`accdm_q_log_share = 0.25`, `qs0p25`), DE sink background enabled by default (`acc_de_sink = yes`), separate daughter hierarchy cutoff `accdm_l_max` (distinct from neutrino `l_max_ncdm`), and parent+clustering-daughter growth factor (`accdm_growth_k`).
- **Laptop compute rule:** single quick smoke checks (~1 min, one process) only. Multi-point bin/l_max convergence ladders go to kruk (`notebooks_test/cluster_scripts/submit_template.pbs`) or Helios.
