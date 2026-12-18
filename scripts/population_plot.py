"""Inferred chirp-mass population (Gaussian peak + power law), marginalised over
all hyperparameters, from the grid likelihood in delta_peak_test.py.

Priors: uniform in mu, alpha, f; log-uniform in sigma (sigma > 0, the grid's
log spacing). The exact delta-function point (sigma = 0) is excluded; it has
negligible posterior weight anyway (see delta_peak_test output).

Top row: intrinsic population p(Mc), normalised within each window.
Bottom row: implied *detected* distribution  p(Mc) Mc^2.2 / norm, compared to a
histogram of event medians (the medians are scattered by measurement error, so
the histogram should look somewhat broader than the curve).

Usage: venv/bin/python scripts/population_plot.py data/gwosc_allevents.json
"""

import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import delta_peak_test as dpt  # noqa: E402
from plot_chirp_mass import load_events, save, style_axes, TEXT, TEXT2, ROOT, FIGDIR  # noqa: E402

BLUE_DARK, BLUE = "#0b4f9c", "#257de0"
HIST = "#c7c7c7"
NDRAW = 4000
NTRACE = 60


def population_draws(res, rng):
    logL = res["logL"].copy()
    logL[0] = -np.inf  # drop sigma = 0 (delta) slice; log-uniform sigma prior on the rest
    w = np.exp(logL - logL.max()).ravel()
    w /= w.sum()
    ess = 1.0 / np.sum(w ** 2)
    idx = rng.choice(w.size, size=NDRAW, p=w)
    k, i, j, l = np.unravel_index(idx, logL.shape)
    sig, mu = res["sig"][k], res["mu"][i]
    alpha, f = dpt.ALPHA[j], dpt.FRAC[l]

    cfg = res["cfg"]
    m = np.linspace(cfg["lo"], cfg["hi"], 1500)
    dm = m[1] - m[0]
    G = np.exp(-0.5 * ((m[None, :] - mu[:, None]) / sig[:, None]) ** 2)
    G /= G.sum(1, keepdims=True) * dm
    P = m[None, :] ** alpha[:, None]
    P /= P.sum(1, keepdims=True) * dm
    pop = f[:, None] * G + (1 - f[:, None]) * P
    det = pop * m ** dpt.SEL_POWER
    det /= det.sum(1, keepdims=True) * dm
    hyper = dict(mu=mu, sigma=sig, alpha=alpha, f=f)
    return m, pop, det, hyper, ess


def band_plot(ax, m, draws, rng, label):
    q = np.percentile(draws, [2.275, 15.87, 50, 84.13, 97.725], axis=0)
    ax.fill_between(m, q[0], q[4], color=BLUE, alpha=0.15, lw=0, label="95% (2σ)")
    ax.fill_between(m, q[1], q[3], color=BLUE, alpha=0.30, lw=0, label="68% (1σ)")
    for t in draws[rng.choice(len(draws), NTRACE, replace=False)]:
        ax.plot(m, t, color=BLUE, lw=0.5, alpha=0.25)
    ax.plot(m, q[2], color=BLUE_DARK, lw=2, label=label)
    return q[4].max()


def main(path):
    ev = load_events(path)
    rng = np.random.default_rng(20261218)
    fig, axs = plt.subplots(2, 2, figsize=(14, 9), dpi=150)
    for col, (name, cfg) in enumerate(dpt.WINDOWS.items()):
        res = dpt.analyse(ev, name, cfg)
        m, pop, det, hyp, ess = population_draws(res, rng)

        print(f"== {name} window {cfg['lo']}-{cfg['hi']} Msun ({res['n']} events); "
              f"effective # grid cells = {ess:.0f}")
        for key, v in hyp.items():
            lo, med, hi = np.percentile(v, [5, 50, 95])
            print(f"   {key:6s} = {med:.3g}  (90%: {lo:.3g} – {hi:.3g})")

        ax = axs[0, col]
        top = band_plot(ax, m, pop, rng, "median")
        ax.set_ylabel(r"$p(\mathcal{M})$  [$M_\odot^{-1}$]")
        ax.set_title(f"Intrinsic population, {cfg['lo']:g}–{cfg['hi']:g} $M_\\odot$ "
                     f"({res['n']} events)", color=TEXT, loc="left", fontsize=12)
        if name == "high":
            ax.set_yscale("log")
            ax.set_ylim(1e-4, None)
        else:
            ax.set_ylim(0, 1.25 * top)

        ax = axs[1, col]
        ax.hist(res["med"], bins=np.linspace(cfg["lo"], cfg["hi"], 45), density=True,
                color=HIST, edgecolor="white", lw=0.8, label="event medians")
        top = band_plot(ax, m, det, rng, "predicted detected")
        ax.set_ylabel(r"$p_{\rm det}(\mathcal{M})$  [$M_\odot^{-1}$]")
        ax.set_title("Implied detected distribution vs. event medians",
                     color=TEXT, loc="left", fontsize=12)
        ax.set_ylim(0, 1.25 * top)

        for ax in axs[:, col]:
            ax.set_xlim(cfg["lo"], cfg["hi"])
            ax.set_xlabel(r"Source-frame chirp mass $\mathcal{M}$ [$M_\odot$]")
            style_axes(ax)
            ax.legend(frameon=False, labelcolor=TEXT, fontsize=9, loc="upper right")

    fig.tight_layout()
    out = save(fig, "population_chirp_mass")
    print(f"-> {out}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ROOT / "data" / "gwosc_allevents.json")
