"""Is there room for a delta function in the source-frame chirp-mass distribution?

Quick hierarchical test using only GWOSC summary statistics (median + 90% CI),
NOT posterior samples.  Within a chirp-mass window we fit

    p(Mc) = f * N(Mc | mu, sigma) + (1 - f) * PowerLaw(Mc | alpha)

(both components normalised on the window) and ask how the likelihood behaves
as sigma -> 0 (sigma = 0 is evaluated exactly as a delta function).

Approximations (all should be checked with posterior samples before believing
anything at the ~1-sigma level):
  * each event's chirp-mass posterior is a split normal with sigma_lo/hi = CI/1.645
    about the median;
  * the PE prior on source-frame chirp mass is taken as  pi(Mc) ∝ Mc  (uniform
    detector-frame component masses), so the likelihood is post / Mc;
  * selection: detectable fraction ∝ Mc^2.2 within the window (VT scaling);
  * only events whose median lies in the window are used.

Usage: venv/bin/python scripts/delta_peak_test.py data/gwosc_allevents.json
"""

import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_chirp_mass import load_events, save, style_axes, TEXT, TEXT2, ROOT, FIGDIR  # noqa: E402

BLUE, ORANGE, GRAY = "#257de0", "#f47230", "#999999"
Z90 = 1.6449
SEL_POWER = 2.2

WINDOWS = {
    "low": dict(lo=5.0, hi=16.0, dm=0.002, mu=(5.5, 15.0, 0.02),
                sig=np.r_[0.0, np.logspace(np.log10(0.01), np.log10(3.0), 40)]),
    "high": dict(lo=16.0, hi=80.0, dm=0.01, mu=(17.0, 60.0, 0.1),
                 sig=np.r_[0.0, np.logspace(np.log10(0.05), np.log10(15.0), 40)]),
}
ALPHA = np.arange(-6.0, 4.01, 0.25)
FRAC = np.linspace(0.0, 1.0, 41)


def split_normal(m, med, slo, shi):
    s = np.where(m < med, slo, shi)
    return np.exp(-0.5 * ((m - med) / s) ** 2) * 2 / (np.sqrt(2 * np.pi) * (slo + shi))


def analyse(ev, name, cfg):
    mc = np.array([e["chirp_mass_source"] for e in ev])
    sel = (mc > cfg["lo"]) & (mc < cfg["hi"])
    evs = [e for e, s in zip(ev, sel) if s]
    med = mc[sel]
    slo = -np.array([e["chirp_mass_source_lower"] for e in evs]) / Z90
    shi = np.array([e["chirp_mass_source_upper"] for e in evs]) / Z90
    n = len(med)

    m = np.arange(cfg["lo"], cfg["hi"] + cfg["dm"] / 2, cfg["dm"])
    dm = cfg["dm"]
    L = split_normal(m[None, :], med[:, None], slo[:, None], shi[:, None]) / m[None, :]  # (n, M)
    S = m ** SEL_POWER

    mu = np.arange(*cfg["mu"])
    sig = cfg["sig"]

    # Gaussian component integrals: IG[s, i, mu], NG[s, mu]
    IG = np.empty((len(sig), n, len(mu)))
    NG = np.empty((len(sig), len(mu)))
    for k, s in enumerate(sig):
        if s == 0.0:
            idx = np.clip(np.round((mu - cfg["lo"]) / dm).astype(int), 0, len(m) - 1)
            IG[k] = L[:, idx]
            NG[k] = S[idx]
        else:
            K = np.exp(-0.5 * ((m[None, :] - mu[:, None]) / s) ** 2)
            K /= K.sum(axis=1, keepdims=True) * dm  # normalised on window
            IG[k] = L @ K.T * dm
            NG[k] = K @ S * dm

    # Power-law component: IP[a, i], NP[a]
    IP = np.empty((len(ALPHA), n))
    NP = np.empty(len(ALPHA))
    for j, a in enumerate(ALPHA):
        p = m ** a
        p /= p.sum() * dm
        IP[j] = L @ p * dm
        NP[j] = (p * S).sum() * dm

    # log-likelihood grid  [sig, mu, alpha, f]
    logL = np.empty((len(sig), len(mu), len(ALPHA), len(FRAC)))
    f = FRAC[None, :, None]
    for k in range(len(sig)):
        IGk = IG[k].T[:, None, :]  # (mu, 1, n)
        for j in range(len(ALPHA)):
            num = f * IGk + (1 - f) * IP[j][None, None, :]  # (mu, F, n)
            num = np.log(np.maximum(num, 1e-300)).sum(-1)  # (mu, F)
            den = FRAC[None, :] * NG[k][:, None] + (1 - FRAC[None, :]) * NP[j]
            logL[k, :, j, :] = num - n * np.log(den)

    best = np.unravel_index(np.argmax(logL), logL.shape)
    Lmax = logL.max()
    # background-only (f = 0)
    logL0 = logL[0, 0, :, 0].max()
    prof_sig = logL.max(axis=(1, 2, 3)) - Lmax
    marg_sig = np.log(np.exp(logL - Lmax).mean(axis=(1, 2, 3)))
    marg_sig -= marg_sig.max()
    delta_mu = logL[0].max(axis=(1, 2)) - logL0  # delta at mu vs no peak
    gauss_mu = logL.max(axis=(0, 2, 3)) - logL0

    res = dict(name=name, n=n, med=med, slo=slo, shi=shi, names=[e["commonName"] for e in evs],
               mu=mu, sig=sig, prof_sig=prof_sig, marg_sig=marg_sig, delta_mu=delta_mu,
               gauss_mu=gauss_mu, best=dict(sigma=sig[best[0]], mu=mu[best[1]],
                                            alpha=ALPHA[best[2]], f=FRAC[best[3]]),
               dlogL_peak=Lmax - logL0, dlogL_delta=prof_sig[0],
               m=m, cfg=cfg, logL=logL)
    # best-fit delta location and frac
    bd = np.unravel_index(np.argmax(logL[0]), logL[0].shape)
    res["best_delta"] = dict(mu=mu[bd[0]], alpha=ALPHA[bd[1]], f=FRAC[bd[2]])
    return res


def plot(res):
    cfg = res["cfg"]
    fig, axs = plt.subplots(1, 3, figsize=(15, 5.2), dpi=150,
                            gridspec_kw=dict(width_ratios=[1.3, 1, 1]))
    # (a) zoomed ranked plot
    ax = axs[0]
    o = np.argsort(res["med"])
    y = np.arange(res["n"])
    ax.errorbar(res["med"][o], y, xerr=[Z90 * res["slo"][o], Z90 * res["shi"][o]],
                fmt="o", ms=3, color=BLUE, ecolor=BLUE, elinewidth=1, alpha=0.8)
    b = res["best"]
    ax.axvline(b["mu"], color=ORANGE, lw=1.5, ls="--",
               label=rf"best peak $\mu$={b['mu']:.2f}, $\sigma$={b['sigma']:.2f}")
    if b["sigma"] > 0:
        ax.axvspan(b["mu"] - b["sigma"], b["mu"] + b["sigma"], color=ORANGE, alpha=0.12, lw=0)
    ax.set_xlim(cfg["lo"], cfg["hi"])
    ax.set_xlabel(r"Source-frame chirp mass [$M_\odot$] (median, 90% CI)")
    ax.set_ylabel("Rank")
    ax.legend(frameon=False, labelcolor=TEXT, loc="upper left", fontsize=9)
    ax.set_title(f"(a) {res['n']} events in {cfg['lo']:g}–{cfg['hi']:g} $M_\\odot$",
                 color=TEXT, loc="left", fontsize=11)
    style_axes(ax)

    # (b) likelihood vs sigma
    ax = axs[1]
    s = res["sig"]
    ax.plot(s[1:], res["prof_sig"][1:], color=BLUE, lw=2, label="profile")
    ax.plot(s[1:], res["marg_sig"][1:], color=ORANGE, lw=2, label="marginal")
    ax.scatter([s[1] * 0.6] * 2, [res["prof_sig"][0], res["marg_sig"][0]],
               color=[BLUE, ORANGE], s=40, zorder=3, edgecolor="white")
    ax.annotate(r"$\delta$ ($\sigma$=0)", (s[1] * 0.6, max(res["prof_sig"][0], -19) + 0.8),
                ha="center", color=TEXT2, fontsize=10)
    ax.axhline(-2, color=GRAY, lw=1, ls=":")
    ax.set_xscale("log")
    ax.set_ylim(-20, 1)
    ax.set_xlabel(r"Peak width $\sigma$ [$M_\odot$]")
    ax.set_ylabel(r"$\Delta\ln\mathcal{L}$ relative to best width")
    ax.legend(frameon=False, labelcolor=TEXT, fontsize=9, loc="lower center")
    ax.set_title("(b) Likelihood of peak width", color=TEXT, loc="left", fontsize=11)
    style_axes(ax)

    # (c) delta location scan
    ax = axs[2]
    ax.plot(res["mu"], res["delta_mu"], color=BLUE, lw=2, label=r"$\delta$-function peak")
    ax.plot(res["mu"], res["gauss_mu"], color=ORANGE, lw=2, label=r"Gaussian peak ($\sigma$ free)")
    ax.axhline(0, color=GRAY, lw=1)
    ax.set_xlabel(r"Peak location $\mu$ [$M_\odot$]")
    ax.set_ylabel(r"$\Delta\ln\mathcal{L}$ vs. power law only")
    ax.legend(frameon=False, labelcolor=TEXT, fontsize=9, loc="upper right")
    ax.set_title("(c) Where could a peak sit?", color=TEXT, loc="left", fontsize=11)
    style_axes(ax)

    fig.tight_layout()
    out = save(fig, f"delta_peak_test_{res['name']}")
    plt.close(fig)
    return out


def main(path):
    ev = load_events(path)
    for name, cfg in WINDOWS.items():
        r = analyse(ev, name, cfg)
        out = plot(r)
        b, bd = r["best"], r["best_delta"]
        print(f"== {name} window {cfg['lo']}-{cfg['hi']} Msun: {r['n']} events")
        print(f"   best Gaussian peak: mu={b['mu']:.2f} sigma={b['sigma']:.3f} f={b['f']:.2f} "
              f"alpha={b['alpha']:.2f}; dlnL vs power law = {r['dlogL_peak']:.1f}")
        print(f"   best delta: mu={bd['mu']:.2f} f={bd['f']:.2f}; "
              f"dlnL(delta) - dlnL(best Gaussian) = {r['dlogL_delta']:.1f} (profile), "
              f"{r['marg_sig'][0]:.1f} (marginal)")
        # width at which profile likelihood drops by 2 (≈ 95% one-sided)
        i_best = np.argmax(r["prof_sig"])
        ok = r["sig"][(r["prof_sig"] > -2.0)]
        print(f"   sigma with dlnL > -2 (profile): {ok.min():.3f} - {ok.max():.3f}")
        print(f"   -> {out}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ROOT / "data" / "gwosc_allevents.json")
