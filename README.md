# darkline-fwm-qed — reproducibility package

Manuscript: "Dark line in stimulated four-wave mixing as a normalization-free probe of the Heisenberg–Euler
coefficient ratio" (D. V. Volkov, I. V. Isgandarov; in preparation for Phys. Rev. D). Zenodo DOI: [to be assigned].

## Layout
- `data/` — all numerical results used in the paper (CSV/JSON/NPZ) and the AxionLimits curves (CAST, PVLAS,
  SAPPHIRES; MIT licence, C. O'Hare, github.com/cajohare/AxionLimits; original references in file headers).
  `data/derived/` — quantities recomputed from the saved maps by `figures/derived.py`.
  `data/reports/` — the track reports (theory notes, beam-simulation results, sensitivity report, reconciliations,
  novelty memo) from which text-sourced numbers are checked.
- `code/theory/theory_derivations.py` — symbolic/numerical amplitudes and zeros; 39 automated checks
  (`python theory_derivations.py` exits 0 only if all pass; `run_log.txt` is a saved run).
- `code/beam/` — vector angular-spectrum quadrature code `beam_sim.py` (`python beam_sim.py` runs the vertex,
  normalization and GKK-2022 benchmark tests, ~30 s) and the production scripts:
  `opal_pw.py` (plane-wave cone zeros), `opal_focus.py` (OPAL-cone maps → opal_maps_yields.npz),
  `opal_cut.py` (cuts → opal_cone_cuts.csv), `opal_zero.py` (→ opal_zero.json), `opal_fisher_maps.py` and
  `opal_fisher.py` (→ opal_fisher_maps.npz, opal_fisher.csv), `opal_table1.py` (OPAL Table I benchmark),
  `b_*.py` (planar test bed: scan_focus.csv, scan_jitter.csv, B_*.csv, b_maps.npz), `a_*.py` (XFEL + two
  optical beams: scan_A*.csv), `bench_beyond.py`, `specpar_test.py`. Production runs take minutes to hours on
  6–8 cores; the scripts expect `beam_sim.py` in the working directory.
- `code/sensitivity/` — independent Monte Carlo emission code (`sensitivity_core.py`, `darkline_lib.py`) and
  the detection/background/shot model `sensitivity.py` (→ sensitivity_tables.csv). Run from `data/`
  (it loads `darkline_maps.npz`, `facility_yields.csv`, `jitter_results.csv`).
- `figures/` — `figstyle.py` (one style; PRD widths 8.6/17.8 cm), `derived.py`, `make_figures.py`;
  `figures/out/` holds the vector PDFs and 300-dpi PNGs.
- `checks/check_numbers.py` — recomputes every quantitative claim of the manuscript from `data/` and checks the
  printed value at its printed precision; lists remaining numeric tokens for manual review.
- `ms/` — REVTeX source, bibliography and figure PDFs as submitted.

## Regenerate figures and checks (≈2 min)
```
cd figures && python derived.py && python make_figures.py
cd ../checks && python check_numbers.py ../ms/darkline_prd.tex
```
Expected: `104/104 registry checks passed`, `30/30 text-sourced checks passed`.

## Compile the manuscript
`tectonic -X compile ms/darkline_prd.tex` (REVTeX 4.2 from the Tectonic/TeX Live 2022 bundle) or
`latexmk -pdf` with any TeX Live ≥ 2020 that ships revtex4-2.

## Provenance of the two codes
The quadrature code (`code/beam`) and the Monte Carlo code (`code/sensitivity`) were written independently
and reconciled (see `data/reports/reconciliation_*.md`). Shot counts are given for both yield sets
(`data/reconciliation_tables.csv`). Provisional inputs: jitter ensemble (4 realizations per level),
backgrounds scaled from one all-optical setup, idealized Gaussian foci, 1.6–2.5° angular cells.

## Software
python 3.11.15, numpy 2.4.6, scipy 1.17.1, pandas 2.3.3, matplotlib 3.11.0, sympy 1.14.0. The code was written with the assistance of generative AI tools; see the manuscript's AI-use declaration.
