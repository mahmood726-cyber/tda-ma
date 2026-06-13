# tda-ma

Topological data analysis for meta-analytic heterogeneity exploration.

An offline, single-file browser tool (`tda_ma.html`) that treats each study in a
meta-analysis as a point in standardized multivariate feature space and applies
topological methods to explore clustering that forest plots and heterogeneity
statistics may not surface. The engine computes distance matrices (Euclidean or
Mahalanobis), builds Vietoris-Rips filtrations, tracks H0/H1 persistence pairs,
renders persistence barcodes/diagrams and a Mapper-style graph, and pools
discovered clusters with DerSimonian-Laird random-effects meta-analysis.

`generate_figures.py` reproduces the manuscript figures (Mapper graph, persistence
barcode, per-cluster forest plots, covariate profiles) from the BCG vaccine dataset
(Colditz et al. 1994) using numpy/scipy/matplotlib.

## Run

- Dashboard: open `tda_ma.html` in any browser (no network access required).
- Figures: `python generate_figures.py` (outputs to `figures/`).
- Tests: `python -m pytest -q`. The dashboard also has a built-in self-test panel.

## Layout

- `tda_ma.html` — the dashboard (canonical copy).
- `e156-submission/` — E156 micro-paper submission bundle (body, protocol, asset copy).
- `generate_figures.py` — manuscript figure generation.
- `paper/`, `docs/` — manuscript and planning notes.

_Status: Active (portfolio registry)._
