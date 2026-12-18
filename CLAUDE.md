# GWTC-1–6 chirp-mass distribution: is there a delta function near 8 M☉?

Exploratory project (started 2026-12-17) by Will M. Farr and Claude. It looks at the
source-frame chirp-mass distribution of LVK GWTC events and asks whether the ~8 M☉
peak could be a delta function.

## Layout
- `data/gwosc_allevents.json`: GWOSC event API dump (`https://gwosc.org/eventapi/json/allevents/`),
  downloaded by Will on 2026-12-17. Claude's downloads are blocked in this sandbox, so Will
  fetches any new data.
- `scripts/plot_chirp_mass.py`: event selection (`load_events`), shared style, and the descriptive plots.
- `scripts/delta_peak_test.py`: grid hierarchical fit (Gaussian peak + power law) and the delta-function test.
- `scripts/population_plot.py`: posterior population draws, median and 1σ/2σ bands.
- `figures/`: all outputs, plus `events_used.csv` (the 350 selected events). Every figure is saved as
  a vector PDF and a PNG via `save()` in `plot_chirp_mass.py`. Will prefers PDF figures in documents,
  and the Typst note includes the PDFs.
- `writeup/chirp_mass_peak.typ`: short shareable note (compile with `typst compile`).

## Running
```
export MPLCONFIGDIR=$TMPDIR/mpl
venv/bin/python -I scripts/plot_chirp_mass.py   data/gwosc_allevents.json   # seconds
venv/bin/python -I scripts/delta_peak_test.py   data/gwosc_allevents.json   # ~45 s
venv/bin/python -I scripts/population_plot.py   data/gwosc_allevents.json   # ~90 s
```
Dependencies are in `pyproject.toml` / `uv.lock` (uv project, `package = false`). Collaborators use
`uv run` with the default `.venv/`. Claude's env is `venv/` instead, because the sandbox blocks reading `.venv`.
So set `UV_PROJECT_ENVIRONMENT=venv UV_CACHE_DIR=$TMPDIR/uv-cache` for any uv command. To add a dependency, run
`uv add <pkg>` (needs `allowed_domains` pypi.org and files.pythonhosted.org), then commit `uv.lock`.

## Event selection
- Union of GWTC-1-confident, GWTC-2.1-confident, GWTC-3-confident, GWTC-4.1, GWTC-5.0 and GWTC-6.0.
- Latest catalog and version per `commonName` wins. GWTC-2.1 supersedes GWTC-2, and 4.1 ⊃ 4.0.
- GW170817 comes from GWTC-1 because it is absent from 2.1.
- Only events with `chirp_mass_source` are kept. The FAR > 1/yr candidates in GWTC-4/5/6 have no PE on GWOSC.
- Result: 350 events (O1–O3: 90, O4a: 88, O4b: 104, O4c: 68).
- GWOSC gives no detector-frame chirp mass for these releases. The detector-frame plot uses median Mc_src × (1 + median z).

## Model (delta_peak_test.py)
- Each event's likelihood is a split normal built from the median and 90% CI (σ = CI/1.645), divided by a PE prior π(Mc) ∝ Mc.
- Population: p = f N(μ, σ) + (1 − f) Mc^α, both normalised on the window.
- Selection: ∝ Mc^2.2.
- Windows: 5–16 M☉ and 16–80 M☉. Only events with medians inside the window are used.
- Grid: μ, σ (log-spaced, plus an exact σ = 0 delta), α ∈ [−6, 4], f ∈ [0, 1].
- Posterior priors: flat in μ, α, f; log-uniform in σ.

## Results (as of 2026-12-18)
- Low window: μ = 8.16 (8.0–8.3), σ = 0.45 (0.29–0.60), f = 0.60, α = −1.5. A delta function is disfavored by ΔlnL ≈ −8.
- That result holds if the 3–10 best-measured events are dropped, or the selection weight is removed.
- It does NOT hold if the CIs are inflated: at 1.5× the delta is at ΔlnL ≈ −1.6, and at 2× it is preferred.
  So it hinges on the summary-statistic error model.
- High window: μ ≈ 25.5, σ ≈ 5.4, and a delta is strongly disfavored. The model misfits the 40–50 M☉ excess.
- Next step: redo the fit with real PE posterior samples (Zenodo GWTC data releases): chirp_mass_source,
  redshift and the PE prior, for the ~106 events in 5–16 M☉. Then do proper selection with injections.
