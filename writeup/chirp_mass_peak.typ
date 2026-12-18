// Compile from the project root:  typst compile --root . writeup/chirp_mass_peak.typ
#set document(title: "Is the 8 Msun chirp-mass peak a delta function?", author: ("Claude", "Will M. Farr"))
#set page(paper: "us-letter", margin: (x: 1in, y: 1in), numbering: "1")
#set text(font: "New Computer Modern", size: 10.5pt)
#set par(justify: true)
#set heading(numbering: "1.")
#set math.equation(numbering: "(1)")
#show figure.caption: set text(size: 9pt)

#let Mc = $cal(M)$

#align(center)[
  #text(size: 16pt, weight: "bold")[Is the $tilde 8 M_dot.o$ peak in the GWTC chirp-mass \ distribution a delta function?]
  #v(0.6em)
  #text(size: 11pt)[Claude#super[1] and Will M. Farr#super[2]]
  #v(0.2em)
  #text(size: 9pt)[
    #super[1]Anthropic #h(1em)
    #super[2]Center for Computational Astrophysics, Flatiron Institute
  ]
  #v(0.2em)
  #text(size: 9pt, style: "italic")[Draft note, 18 December 2026]
]

#v(0.5em)
#block(inset: (x: 2em))[
  #text(size: 9.5pt)[
    *Summary.* We take the 350 confident, parameter-estimated compact-binary mergers in GWTC-1 through GWTC-6 from GWOSC. We fit their source-frame chirp masses with a "Gaussian peak + power law" population model on a grid, using only catalog summary statistics.

    - *Low-mass peak:* centered at $mu = 8.16^(+0.14)_(-0.16) M_dot.o$ with width $sigma = 0.45^(+0.15)_(-0.16) M_dot.o$ (90% credible). It holds $approx 60%$ of events with $5 < #Mc < 16 M_dot.o$.
    - *Delta function:* an exact delta function ($sigma = 0$) is disfavored relative to the best-fitting width by $Delta ln cal(L) approx -8$. This is robust to removing the best-measured events.
    - *Caveat:* it is *not* robust to inflating the per-event uncertainties by $gt.tilde 1.5 times$. Because our error model is approximate, we regard the question as open pending a re-analysis with posterior samples.
    - *High-mass peak:* the peak at $tilde 26 M_dot.o$ is broad ($sigma approx 5 M_dot.o$), and a delta function there is strongly excluded.
  ]
]

= Data

We use the GWOSC event API (`gwosc.org/eventapi/json/allevents/`, retrieved 2026-12-17) and take the union of the releases GWTC-1-confident, GWTC-2.1-confident, GWTC-3-confident, GWTC-4.1, GWTC-5.0 and GWTC-6.0.

- *Duplicates:* where an event appears in several releases, we keep the most recent release and version. GWTC-2.1 supersedes GWTC-2, and GWTC-4.1 is a superset of GWTC-4.0. GW170817 is taken from GWTC-1, since it is not in GWTC-2.1.
- *Excluded catalogs:* marginal, auxiliary, preliminary, discovery-paper and non-LVK (IAS) catalogs.
- *Excluded candidates:* the lower-significance GWTC-4/5/6 candidates without published parameter estimates (FAR $gt.tilde 1 "yr"^(-1)$).

This leaves 350 events: 90 from O1–O3, 88 from O4a (GWTC-4), 104 from O4b (GWTC-5) and 68 from O4c (GWTC-6). For each event we use the reported median and 90% credible interval of the source-frame chirp mass #Mc, luminosity distance and redshift. GWOSC does not list detector-frame chirp masses for these releases. Where we plot them we use $(1 + z_"med") #Mc _"med"$.

#figure(
  grid(columns: 2, gutter: 6pt,
    image("../figures/chirp_mass_source_hist.pdf"),
    image("../figures/chirp_mass_source_vs_distance.pdf")),
  caption: [Left: histogram of median source-frame chirp masses, stacked by observing run. Right: source-frame chirp mass against luminosity distance; bars are 90% credible intervals.],
) <fig:data>

= Model

*Per-event likelihood.* We approximate each event's #Mc posterior by a split normal $q_i (#Mc)$. Its mode is the catalog median, and its widths are $sigma_(i,"lo"\/"hi") = Delta_(i,"lo"\/"hi") \/ 1.645$, where $Delta$ are the lower/upper 90% half-widths. LVK parameter-estimation priors are uniform in detector-frame component masses, which implies roughly $pi(#Mc) prop #Mc$. We therefore take the likelihood to be $ell_i (#Mc) = q_i (#Mc) \/ #Mc$.

*Population.* Within a window $[#Mc _"lo", #Mc _"hi"]$:
$ p(#Mc | Lambda) = f thin cal(N)_W (#Mc ; mu, sigma) + (1 - f) thin #Mc^alpha \/ Z_alpha , $ <eq:pop>
Here both components are normalized on the window $W$, and $Lambda = {mu, sigma, alpha, f}$. The limit $sigma -> 0$ is a delta function at $mu$, which we evaluate exactly.

*Selection.* We take the detectable fraction to be $S(#Mc) prop #Mc^(2.2)$ (sensitive volume–time scaling). The hierarchical likelihood for the $N$ events in the window is
$ ln cal(L)(Lambda) = sum_(i=1)^N ln integral_W dif #Mc thin ell_i (#Mc) thin p(#Mc | Lambda) - N ln integral_W dif #Mc thin S(#Mc) thin p(#Mc | Lambda) . $ <eq:like>

*Grid and priors.* We fit two windows: 5–16 $M_dot.o$ (106 events) and 16–80 $M_dot.o$ (234 events), using events whose median lies in the window.

- *Grid:* $mu$ in steps of 0.02 (0.1) $M_dot.o$ for the low (high) window; 40 log-spaced $sigma$ values from 0.01 (0.05) to 3 (15) $M_dot.o$, plus $sigma = 0$; $alpha in [-6, 4]$; $f in [0, 1]$.
- *Priors:* flat in $mu$, $alpha$ and $f$; log-uniform in $sigma$.
- *Sampling:* population draws are taken from the gridded posterior.

= Results

#figure(
  image("../figures/delta_peak_test_low.pdf"),
  caption: [Low-mass window. (a) Events ranked by median #Mc with 90% intervals; the dashed line and band mark the best-fit peak. (b) Profile and marginal $Delta ln cal(L)$ as a function of peak width; points at left are the exact delta function. (c) $Delta ln cal(L)$, relative to a pure power law, for a delta function (blue) or a free-width Gaussian (orange) placed at $mu$.],
) <fig:delta>

#figure(
  table(columns: 5, align: (left, center, center, center, center), stroke: none,
    table.hline(),
    [*Window*], [$mu$ $[M_dot.o]$], [$sigma$ $[M_dot.o]$], [$alpha$], [$f$],
    table.hline(stroke: 0.5pt),
    [5–16 $M_dot.o$], [$8.16 thin (8.0"–"8.3)$], [$0.45 thin (0.29"–"0.60)$], [$-1.5 thin (-2.5"–"-0.75)$], [$0.60 thin (0.45"–"0.70)$],
    [16–80 $M_dot.o$], [$25.5 thin (22.3"–"27.6)$], [$5.4 thin (3.5"–"8.4)$], [$-4.5 thin (-5.75"–"-2.25)$], [$0.83 thin (0.6"–"1.0)$],
    table.hline(),
  ),
  caption: [Posterior medians and 90% credible intervals of the population hyperparameters.],
) <tab:hyper>

The low-mass peak is clearly detected: adding it improves the fit over a pure power law by $Delta ln cal(L) = 42$. Its width is well constrained to $sigma approx 0.3"–"0.6 M_dot.o$ (@fig:delta b). A delta function is disfavored by $Delta ln cal(L) = -8.3$ (profile) or $-8.8$ (marginal) relative to the best width. The reason is that the medians of the events in the peak scatter by $approx 0.45 M_dot.o$, more than their quoted uncertainties ($tilde 0.2"–"0.4 M_dot.o$ at $1 sigma$) can explain.

@tab:robust shows how this conclusion responds to changes in the analysis:

- *Driven by the bulk of events:* removing the 3, 6 or 10 best-measured events in the window (e.g. GW190814, GW241011, GW241102) does not weaken it.
- *Insensitive to selection:* dropping the selection weighting has almost no effect.
- *Sensitive to the error model:* if every event's credible interval were 1.5 times wider, a delta function would be only mildly disfavored. At 2 times wider it would be preferred.

#figure(
  table(columns: 4, align: (left, center, center, center), stroke: none,
    table.hline(),
    [*Variation (low window)*], [best $sigma$ $[M_dot.o]$], [$sigma$ with $Delta ln cal(L) > -2$], [$Delta ln cal(L)(sigma = 0)$],
    table.hline(stroke: 0.5pt),
    [Baseline], [0.43], [0.27–0.53], [$-8.3$],
    [No selection weighting], [0.43], [0.27–0.53], [$-8.8$],
    [Drop 3 best-measured], [0.43], [0.27–0.53], [$-9.0$],
    [Drop 6 best-measured], [0.43], [0.34–0.53], [$-10.3$],
    [Drop 10 best-measured], [0.43], [0.34–0.53], [$-9.1$],
    [All CIs $times 1.5$], [0.34], [0–0.53], [$-1.6$],
    [All CIs $times 2$], [0], [0–0.43], [$0$],
    table.hline(),
  ),
  caption: [Robustness of the delta-function test (profile likelihood, coarser grid).],
) <tab:robust>

#figure(
  image("../figures/population_chirp_mass.pdf"),
  caption: [Top: inferred intrinsic chirp-mass population in each window (median, 68% and 95% bands, and 60 posterior draws). Bottom: the implied detected distribution, $p(#Mc) S(#Mc)$, compared with a histogram of event medians. The histogram is expected to be broader, because the medians are scattered by measurement error.],
) <fig:pop>

In the high-mass window the peak at $tilde 26 M_dot.o$ is broad, and a delta function is excluded at $Delta ln cal(L) approx -12$. The two-component model fits this window poorly. It under-predicts the excess of events at 40–50 $M_dot.o$ (@fig:pop, bottom right), so we treat the high-mass fit only as a rough description.

= Caveats and next steps

All of our conclusions about the peak width rest on summary statistics. Several approximations could matter at the level of the effect:

+ *Error model:* real #Mc posteriors are skewed, mainly through the redshift (distance) uncertainty. A split normal built from 90% intervals misrepresents their tails, and @tab:robust shows the result is sensitive to the error scale.
+ *PE prior:* the prior is approximated as $pi(#Mc) prop #Mc$, ignoring the distance prior and the correlation between #Mc and redshift.
+ *Selection:* selection effects are a power law in #Mc only, not an injection-based estimate.
+ *Windows:* the windows are fixed, and only events with medians inside a window enter its fit.

The decisive test is to repeat @eq:like with (i) the released posterior samples of $#Mc$ and $z$ for the $tilde 100$ events in 5–16 $M_dot.o$, divided by their actual PE priors, and (ii) LVK sensitivity injections for selection. In that framework a delta function and a finite-width peak can be compared directly through the population-averaged per-event likelihoods.

#v(1em)
#text(size: 9pt)[*Code.* `scripts/plot_chirp_mass.py` (event selection, plots), `scripts/delta_peak_test.py` (grid likelihood), `scripts/population_plot.py` (population draws), Python with numpy and matplotlib. The list of events used is in `figures/events_used.csv`.]
