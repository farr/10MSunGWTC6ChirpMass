"""Chirp-mass distribution of LVK GWTC events (GWTC-1 through GWTC-6).

Reads the GWOSC "allevents" JSON dump, builds a de-duplicated list of
confident catalog events with parameter estimates, and makes:

  figures/chirp_mass_source_hist.png      -- histogram of source-frame chirp mass
  figures/chirp_mass_det_vs_distance.png  -- detector-frame chirp mass vs. luminosity distance

Usage:  venv/bin/python scripts/plot_chirp_mass.py data/gwosc_allevents.json
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIGDIR = ROOT / "figures"

# Catalog releases to use, in order of precedence (later supersedes earlier for
# the same event).  GWTC-2 is superseded by GWTC-2.1; GWTC-4.0 by GWTC-4.1.
CATALOGS = [
    "GWTC-1-confident",
    "GWTC-2.1-confident",
    "GWTC-3-confident",
    "GWTC-4.1",
    "GWTC-5.0",
    "GWTC-6.0",
]

# Grouping for colour (scatter plots validate for at most three categorical hues).
GROUPS = {
    "GWTC-1-confident": "O1–O3 (GWTC-1–3)",
    "GWTC-2.1-confident": "O1–O3 (GWTC-1–3)",
    "GWTC-3-confident": "O1–O3 (GWTC-1–3)",
    "GWTC-4.1": "O4a (GWTC-4)",
    "GWTC-5.0": "O4b (GWTC-5)",
    "GWTC-6.0": "O4c (GWTC-6)",
}
GROUP_ORDER = ["O1–O3 (GWTC-1–3)", "O4a (GWTC-4)", "O4b (GWTC-5)", "O4c (GWTC-6)"]

# Palette (light mode): blue, aqua, violet, orange.  Not all-pairs validated for
# four hues, so the scatter also uses distinct marker shapes as secondary encoding.
COLORS = {
    "O1–O3 (GWTC-1–3)": "#257de0",
    "O4a (GWTC-4)": "#00b894",
    "O4b (GWTC-5)": "#6a4ce2",
    "O4c (GWTC-6)": "#f47230",
}
MARKERS = {
    "O1–O3 (GWTC-1–3)": "o",
    "O4a (GWTC-4)": "s",
    "O4b (GWTC-5)": "D",
    "O4c (GWTC-6)": "^",
}
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e5e5e5"


def load_events(path):
    events = json.load(open(path))["events"]
    rank = {c: i for i, c in enumerate(CATALOGS)}
    best = {}
    for e in events.values():
        cat = e["catalog.shortName"]
        if cat not in rank or e.get("chirp_mass_source") is None:
            continue
        name = e["commonName"]
        key = (rank[cat], e["version"])
        if name not in best or key > best[name][0]:
            best[name] = (key, e)
    out = [v[1] for v in best.values()]
    out.sort(key=lambda e: e["GPS"])
    return out


def save(fig, stem):
    """Save a figure as vector PDF (for papers) and PNG (for quick viewing)."""
    for ext in ("pdf", "png"):
        fig.savefig(FIGDIR / f"{stem}.{ext}")
    return FIGDIR / f"{stem}.pdf"


def style_axes(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(TEXT2)
    ax.tick_params(colors=TEXT2, which="both")
    ax.xaxis.label.set_color(TEXT)
    ax.yaxis.label.set_color(TEXT)
    ax.grid(True, which="major", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def main(path):
    FIGDIR.mkdir(exist_ok=True)
    ev = load_events(path)

    mc = np.array([e["chirp_mass_source"] for e in ev])
    z = np.array([e["redshift"] for e in ev])
    dl = np.array([e["luminosity_distance"] for e in ev])
    dl_lo = -np.array([e["luminosity_distance_lower"] or 0 for e in ev])
    dl_hi = np.array([e["luminosity_distance_upper"] or 0 for e in ev])
    # Detector-frame chirp mass from catalogue medians: Mc_det ≈ Mc_src (1+z).
    # (GWOSC does not list detector-frame chirp mass for these releases.)
    mc_det = mc * (1 + z)
    grp = np.array([GROUPS[e["catalog.shortName"]] for e in ev])

    with open(ROOT / "figures" / "events_used.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "catalog", "version", "GPS", "chirp_mass_source",
                    "redshift", "luminosity_distance_Mpc", "chirp_mass_det_approx"])
        for e, m in zip(ev, mc_det):
            w.writerow([e["commonName"], e["catalog.shortName"], e["version"], e["GPS"],
                        e["chirp_mass_source"], e["redshift"], e["luminosity_distance"],
                        round(m, 3)])

    print(f"{len(ev)} events")
    for g in GROUP_ORDER:
        print(f"  {g}: {np.sum(grp == g)}")

    plt.rcParams.update({"font.size": 11, "font.family": "sans-serif"})

    # ---- Figure 1: source-frame chirp mass histogram (stacked by run) ----
    fig, ax = plt.subplots(figsize=(8, 4.8), dpi=150)
    bins = np.logspace(np.log10(0.8), np.log10(150), 41)
    data = [mc[grp == g] for g in GROUP_ORDER]
    ax.hist(data, bins=bins, stacked=True, color=[COLORS[g] for g in GROUP_ORDER],
            label=[f"{g}  (N={len(d)})" for g, d in zip(GROUP_ORDER, data)],
            edgecolor="white", linewidth=1.0)
    ax.set_xscale("log")
    ax.set_xlabel(r"Source-frame chirp mass $\mathcal{M}$ [$M_\odot$]")
    ax.set_ylabel("Number of events")
    ax.set_xticks([1, 2, 5, 10, 20, 50, 100])
    ax.set_xticklabels(["1", "2", "5", "10", "20", "50", "100"])
    style_axes(ax)
    ax.grid(False, axis="x")
    ax.legend(frameon=False, labelcolor=TEXT, loc="upper left")
    ax.set_title(f"Source-frame chirp masses, GWTC-1 – GWTC-6 ({len(ev)} events, median estimates)",
                 color=TEXT, loc="left", fontsize=12)
    fig.tight_layout()
    save(fig, "chirp_mass_source_hist")
    plt.close(fig)

    # ---- Figure 2: detector-frame chirp mass vs luminosity distance ----
    fig, ax = plt.subplots(figsize=(8, 5.6), dpi=150)
    for g in GROUP_ORDER:
        s = grp == g
        ax.errorbar(dl[s], mc_det[s], xerr=[dl_lo[s], dl_hi[s]], fmt="none",
                    ecolor=COLORS[g], alpha=0.25, lw=1, zorder=1)
        ax.scatter(dl[s], mc_det[s], s=28, marker=MARKERS[g], color=COLORS[g],
                   edgecolor="white", linewidth=0.8, label=f"{g}  (N={s.sum()})", zorder=2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Luminosity distance $d_L$ [Mpc]")
    ax.set_ylabel(r"Detector-frame chirp mass $(1+z)\,\mathcal{M}$ [$M_\odot$]")
    ax.set_yticks([1, 2, 5, 10, 20, 50, 100, 200])
    ax.set_yticklabels(["1", "2", "5", "10", "20", "50", "100", "200"])
    ax.set_xlim(20, 2.5e4)
    ax.set_xticks([30, 100, 300, 1000, 3000, 10000])
    ax.set_xticklabels(["30", "100", "300", "1000", "3000", "10000"])
    style_axes(ax)
    ax.legend(frameon=False, labelcolor=TEXT, loc="upper left")
    ax.set_title("Detector-frame chirp mass vs. distance (medians; bars = 90% CI on $d_L$)",
                 color=TEXT, loc="left", fontsize=12)
    fig.tight_layout()
    save(fig, "chirp_mass_det_vs_distance")
    plt.close(fig)

    # ---- Figure 3: source-frame chirp mass vs distance, 90% CIs on both ----
    mc_lo = -np.array([e["chirp_mass_source_lower"] for e in ev])
    mc_hi = np.array([e["chirp_mass_source_upper"] for e in ev])
    fig, ax = plt.subplots(figsize=(8, 5.6), dpi=150)
    for g in GROUP_ORDER:
        s = grp == g
        ax.errorbar(dl[s], mc[s], xerr=[dl_lo[s], dl_hi[s]], yerr=[mc_lo[s], mc_hi[s]],
                    fmt="none", ecolor=COLORS[g], alpha=0.3, lw=1, zorder=1)
        ax.scatter(dl[s], mc[s], s=28, marker=MARKERS[g], color=COLORS[g],
                   edgecolor="white", linewidth=0.8, label=f"{g}  (N={s.sum()})", zorder=2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(20, 2.5e4)
    ax.set_xlabel(r"Luminosity distance $d_L$ [Mpc]")
    ax.set_ylabel(r"Source-frame chirp mass $\mathcal{M}$ [$M_\odot$]")
    ax.set_yticks([1, 2, 5, 10, 20, 50, 100])
    ax.set_yticklabels(["1", "2", "5", "10", "20", "50", "100"])
    ax.set_xticks([30, 100, 300, 1000, 3000, 10000])
    ax.set_xticklabels(["30", "100", "300", "1000", "3000", "10000"])
    style_axes(ax)
    ax.legend(frameon=False, labelcolor=TEXT, loc="upper left")
    ax.set_title("Source-frame chirp mass vs. distance (medians, 90% CIs)",
                 color=TEXT, loc="left", fontsize=12)
    fig.tight_layout()
    save(fig, "chirp_mass_source_vs_distance")
    plt.close(fig)

    # ---- Figure 4: ranked "caterpillar" plot of source-frame chirp mass ----
    order = np.argsort(mc)
    fig, ax = plt.subplots(figsize=(8, 9), dpi=150)
    y = np.arange(len(mc))
    for g in GROUP_ORDER:
        s = grp[order] == g
        ax.errorbar(mc[order][s], y[s], xerr=[mc_lo[order][s], mc_hi[order][s]],
                    fmt=MARKERS[g], ms=3.5, color=COLORS[g], ecolor=COLORS[g],
                    elinewidth=1, alpha=0.85, label=g)
    ax.set_xscale("log")
    ax.set_xticks([1, 2, 5, 10, 20, 50, 100])
    ax.set_xticklabels(["1", "2", "5", "10", "20", "50", "100"])
    ax.set_xlabel(r"Source-frame chirp mass $\mathcal{M}$ [$M_\odot$] (median, 90% CI)")
    ax.set_ylabel("Event rank (sorted by median chirp mass)")
    style_axes(ax)
    ax.legend(frameon=False, labelcolor=TEXT, loc="upper left")
    ax.set_title(f"All {len(mc)} events, ranked by chirp mass", color=TEXT, loc="left", fontsize=12)
    fig.tight_layout()
    save(fig, "chirp_mass_source_ranked")
    plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ROOT / "data" / "gwosc_allevents.json")
