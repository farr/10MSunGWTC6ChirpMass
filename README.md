# Is the ~8 M☉ chirp-mass peak a delta function?

An exploratory look at the source-frame chirp-mass distribution of the LVK
gravitational-wave transient catalogs (GWTC-1 through GWTC-6). The question:
the distribution has a sharp peak near 8 M☉. Is it consistent with a delta
function (every system in the peak having the same chirp mass), or does it have
a measurable intrinsic width?

Will M. Farr and Claude (Anthropic), December 2026.

**Status:** preliminary. Everything here uses only the catalog *summary
statistics* (median and 90% credible interval) from GWOSC, not posterior
samples. See [Caveats](#caveats-and-next-steps).

The short note in [`writeup/chirp_mass_peak.pdf`](writeup/chirp_mass_peak.pdf)
has the full story, with figures.

## Summary of results

- **Low-mass peak (5–16 M☉ window):** centred at μ = 8.16 (8.0–8.3) M☉ with
  width σ = 0.45 (0.29–0.60) M☉ (90% credible). It holds about 60% of the
  events in the window. Adding the peak improves the fit over a pure power law
  by ΔlnL ≈ 42.
- **Delta function:** an exact delta (σ = 0) is disfavoured relative to the
  best-fitting width by ΔlnL ≈ −8. That is robust to dropping the 3–10
  best-measured events and to removing the selection weighting.
- **But:** it is *not* robust to the per-event error model. If every event's
  credible interval is inflated by 1.5×, the delta is only at ΔlnL ≈ −1.6. At 2×
  it is preferred. So the answer hinges on how well a split normal built from a
  90% interval represents the real posteriors.
- **High-mass peak (16–80 M☉ window):** broad (μ ≈ 25.5, σ ≈ 5.4 M☉), and a
  delta function is strongly excluded. The two-component model misfits the
  excess at 40–50 M☉, so treat that fit as a rough description only.

## Data and event selection

`data/gwosc_allevents.json` is a dump of the GWOSC event API
(<https://gwosc.org/eventapi/json/allevents/>), downloaded 2026-12-17.

Events are the union of GWTC-1-confident, GWTC-2.1-confident,
GWTC-3-confident, GWTC-4.1, GWTC-5.0 and GWTC-6.0:

- For each `commonName`, the latest catalog and version wins (GWTC-2.1
  supersedes GWTC-2; 4.1 supersedes 4.0). GW170817 comes from GWTC-1, since it is
  absent from GWTC-2.1.
- Only events with a `chirp_mass_source` estimate are kept. The FAR > 1/yr
  candidates in GWTC-4/5/6 have no parameter estimates on GWOSC.
- Result: **350 events** (O1–O3: 90, O4a: 88, O4b: 104, O4c: 68). The list is
  in `figures/events_used.csv`.

GWOSC gives no detector-frame chirp mass for these releases. The
detector-frame plot uses median M_c,src × (1 + median z).

## Model

Implemented in `scripts/delta_peak_test.py`, as a grid evaluation of a
hierarchical likelihood.

- **Per-event likelihood:** a split normal from the median and 90% CI
  (σ_lo/hi = CI / 1.645), divided by an approximate PE prior π(M_c) ∝ M_c.
- **Population:** p(M_c) = f N(μ, σ) + (1 − f) M_c^α, both components
  normalised on the window.
- **Selection:** detectable fraction ∝ M_c^2.2.
- **Windows:** 5–16 M☉ and 16–80 M☉, fitted separately. An event enters a
  window's fit only if its median lies inside it.
- **Grid:** μ; σ log-spaced, plus an exact σ = 0 delta; α ∈ [−6, 4];
  f ∈ [0, 1].
- **Priors for the posterior:** flat in μ, α and f; log-uniform in σ.

## Repository layout

```
data/gwosc_allevents.json      GWOSC event API dump (input)
scripts/plot_chirp_mass.py     event selection (load_events), shared plot style, descriptive plots
scripts/delta_peak_test.py     grid hierarchical fit and the delta-function test
scripts/population_plot.py     posterior population draws, median and 1σ/2σ bands
figures/                       all outputs (PDF and PNG), plus events_used.csv
writeup/chirp_mass_peak.typ    short note (Typst source); chirp_mass_peak.pdf is the compiled version
```

## Running

Dependencies (numpy and matplotlib) are managed with
[uv](https://docs.astral.sh/uv/): see `pyproject.toml` and the pinned
`uv.lock`. `uv run` creates the environment on first use.

```sh
uv sync                     # optional: create .venv/ from uv.lock up front

uv run scripts/plot_chirp_mass.py  data/gwosc_allevents.json   # seconds
uv run scripts/delta_peak_test.py  data/gwosc_allevents.json   # ~45 s
uv run scripts/population_plot.py  data/gwosc_allevents.json   # ~90 s
```

All figures are written to `figures/`. To rebuild the note:

```sh
typst compile --root . writeup/chirp_mass_peak.typ
```

## Caveats and next steps

The conclusions about the peak width rest on approximations that could matter
at the level of the effect:

1. **Error model.** Real chirp-mass posteriors are skewed, mainly through the
   redshift uncertainty. A split normal from 90% intervals misrepresents the
   tails, and the result is sensitive to the error scale.
2. **PE prior.** Approximated as π(M_c) ∝ M_c, ignoring the distance prior and
   the M_c–z correlation.
3. **Selection.** A power law in M_c only, not an injection-based estimate.
4. **Windows.** Fixed, and membership is by median.

The decisive test is to redo the fit with the released posterior samples
(chirp_mass_source, redshift and the actual PE prior) for the ~106 events in
5–16 M☉, from the GWTC Zenodo data releases, and to use LVK sensitivity
injections for selection.

## License

Code is released under the MIT License; see [`LICENSE`](LICENSE). The event data
in `data/` come from the Gravitational Wave Open Science Center
(<https://gwosc.org>) and are subject to GWOSC's terms of use and
acknowledgement requirements.
