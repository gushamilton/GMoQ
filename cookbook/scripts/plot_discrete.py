"""Rebuild figures for the hurdle, Tobit and dominance recipes.

Usage: python scripts/plot_discrete.py /path/to/gmoq-paper-code
Requires numpy, scipy, pandas and matplotlib. All empirical inputs are released
CSV aggregates in gushamilton/gmoq-paper-code. The threshold illustrations use
seeded samples, independent of the UK Biobank results.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, PercentFormatter
from scipy.stats import norm, lognorm


TEAL = "#165e60"
ORANGE = "#b8552e"
GOLD = "#a08030"
INK = "#263d42"
MUTED = "#576a6c"
GRID = "#dfe7e5"
TAUS = np.round(np.linspace(.02, .98, 45), 3)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 12, "axes.labelsize": 13,
    "xtick.labelsize": 11, "ytick.labelsize": 11, "axes.labelcolor": INK,
    "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "svg.fonttype": "none", "svg.hashsalt": "gmoq-cookbook-thresholds",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.spines.left": False, "axes.edgecolor": "#a2b2af",
    "axes.labelpad": 7, "legend.frameon": False, "legend.fontsize": 11,
    "savefig.facecolor": "white"
})


def axis_style(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", linewidth=.7, color=GRID)
    ax.tick_params(axis="y", length=0, pad=6)
    ax.tick_params(axis="x", length=3)


def tau_axis(ax):
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("Phenotype percentile")


def legend(ax, ncol=2):
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.02), ncol=ncol,
              borderaxespad=0, handlelength=1.7, columnspacing=1.4)


def save(fig, target):
    fig.savefig(target, bbox_inches="tight", pad_inches=.12, metadata={"Date": None})
    plt.close(fig)


def captions(folder, slug, distribution, profiles):
    payload = {"distribution": distribution, "profiles": profiles}
    (folder / f"{slug}-captions.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n")


def threshold_cdf(sample, floor, xlim, xlabel, floor_name, path):
    """Empirical CDF shows the atom and continuous observations on the same scale."""
    values = np.sort(sample)
    probability = np.arange(1, len(values) + 1) / len(values)
    mass = np.mean(sample == floor)
    quantiles = np.quantile(sample, TAUS, method="median_unbiased")
    tied = quantiles == floor
    fig, ax = plt.subplots(figsize=(8.5, 3.6))
    axis_style(ax)
    # Sampling the ordered observations keeps the SVG small. Retain the exact jump.
    pos = np.unique(np.r_[0, np.flatnonzero(sample == floor).size - 1,
                           np.linspace(0, len(values) - 1, 1100, dtype=int)])
    ax.plot(values[pos], probability[pos], c=TEAL, lw=2.1, zorder=2)
    ax.vlines(floor, 0, mass, color=ORANGE, lw=2.3, zorder=2)
    ax.scatter(quantiles[~tied], TAUS[~tied], c=TEAL, s=17, zorder=3,
               label="Distinct quantile")
    ax.scatter(quantiles[tied], TAUS[tied], facecolors="white", edgecolors=ORANGE,
               s=22, linewidths=1.2, zorder=4, label=f"Quantile tied at {floor_name}")
    ax.annotate(f"{tied.sum()} of 45 tied", xy=(floor, mass * .46),
                xytext=(26, 0), textcoords="offset points", va="center",
                fontsize=11, color=ORANGE)
    ax.set(xlim=xlim, ylim=(0, 1.02), xlabel=xlabel, ylabel="Cumulative share")
    ax.set_yticks([0, .25, .50, .75, 1])
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.xaxis.set_major_locator(MaxNLocator(nbins=7, min_n_ticks=4))
    legend(ax)
    save(fig, path)
    return tied.sum()


def hurdle(folder):
    p0, m, s = .30, 0., .55
    rng = np.random.default_rng(11191)
    sample = rng.lognormal(m, s, 24000)
    sample[rng.random(sample.size) < p0] = 0
    tied = threshold_cdf(sample, 0., (-.13, 3.7), "Recorded value (arbitrary units)",
                         "zero", folder / "hurdle-distribution.svg")

    ok = TAUS > p0
    u = (TAUS[ok] - p0) / (1 - p0)
    dist = lognorm(s=s, scale=np.exp(m))
    q = dist.ppf(u)
    gamma = p0 * (1 - u) / dist.pdf(q)
    fig, ax = plt.subplots(figsize=(8.5, 3.6))
    axis_style(ax)
    ax.axvspan(0, 100 * p0, color="#f5ede6", zorder=0)
    ax.text(100 * p0 / 2, .51, "At zero", transform=ax.get_xaxis_transform(),
            ha="center", color=MUTED)
    ax.plot(100 * TAUS[ok], gamma, c=TEAL, marker="o", ms=3,
            lw=2.2, label="Log-odds of a positive value")
    ax.plot(100 * TAUS[ok], q, c=ORANGE, marker="s", ms=2.8,
            ls="--", lw=2, label="Positive log-location")
    tau_axis(ax)
    ax.set(ylim=(0, None), ylabel="Quantile derivative")
    legend(ax)
    save(fig, folder / "hurdle-profiles.svg")
    captions(folder, "hurdle",
        f"Simulated hurdle phenotype, 24,000 observations. The model assigns 30% probability to zero and a log-normal distribution to positive measurements (log-location 0, log-SD 0.55). Each dot marks one of the 45 requested percentiles, including the {tied} that coincide at zero.",
        "Analytic Stage 2 weight columns for the simulated hurdle model. Each line gives the local change in a positive quantile per unit change in one parameter, holding the other fixed. The shaded quantiles lie in the zero mass and are omitted from the continuous projection.")


def tobit(root, folder):
    floor, mass, s = .35, .157, .62
    m = np.log(floor) - s * norm.ppf(mass)
    rng = np.random.default_rng(22962)
    sample = np.maximum(floor, rng.lognormal(m, s, 24000))
    tied = threshold_cdf(sample, floor, (.21, 2.62), "Recorded testosterone (nmol/L)",
                         "floor", folder / "tobit-distribution.svg")

    data = pd.read_csv(root / "03_testosterone/censoring_tobit/testo_tobit_gmoq_results.csv")
    female = data.loc[data.is_fem].dropna(subset=["b_tobit", "b_f_cens_ols", "b_f_drop"])
    x = female.b_tobit
    fig, (a, b) = plt.subplots(2, 1, figsize=(8.5, 6.0))
    fig.subplots_adjust(hspace=1.03)
    for ax in (a, b):
        axis_style(ax)
    a.axvspan(0, 100 * mass, color="#f5ede6")
    a.text(100 * mass / 2, .46, "Floor", transform=a.get_xaxis_transform(),
           ha="center", color=MUTED)
    ok = TAUS > mass
    a.plot(100 * TAUS[ok], np.ones(ok.sum()), c=TEAL, lw=2.2,
           label="Latent log-location")
    a.plot(100 * TAUS[ok], norm.ppf(TAUS[ok]), c=ORANGE, lw=2.0,
           ls="--", label="Latent log-scale SD")
    a.axhline(0, color=GRID, lw=1)
    a.set_ylim(-1.35, 2.3)
    tau_axis(a)
    a.set_ylabel("Quantile derivative")
    legend(a)
    limits = [min(x.min(), female.b_f_cens_ols.min()) * 1.08,
              max(x.max(), female.b_f_cens_ols.max()) * 1.08]
    b.plot(limits, limits, c="#738885", ls=":", lw=1.2, zorder=1)
    b.scatter(x, female.b_f_cens_ols, s=14, color=TEAL, alpha=.74,
              linewidths=0, label="Censored G-MoQ", zorder=3)
    b.scatter(x, female.b_f_drop, s=17, ec=ORANGE, fc="none", alpha=.79,
              linewidths=.9, marker="s", label="OLS after dropping censored values", zorder=2)
    b.set(xlim=limits, ylim=limits, xlabel="Exact Tobit effect (log nmol/L per allele)",
          ylabel="Estimated effect")
    b.yaxis.set_major_locator(MaxNLocator(4))
    legend(b)
    save(fig, folder / "tobit-profiles.svg")
    captions(folder, "tobit",
        f"Simulated measurements from 24,000 people. A log-normal latent distribution was calibrated so that 15.7% fall below 0.35 nmol/L, matching the female testosterone assay example. The curve shows the recorded values, with {tied} requested quantiles at the floor.",
        f"Top, analytic location and SD derivatives on the log scale for a Gaussian latent log-trait, shown only at interior quantiles. Bottom, signed published estimates for {len(female)} UK Biobank female lead variants. The dotted line marks equality with exact Tobit maximum likelihood. The origin-constrained slope is 0.992 for censored G-MoQ and 0.578 after dropping censored observations (Extended Data Fig. 1).")


def dominance(root, folder):
    baseline = pd.read_csv(root / "01_data/baseline_quantiles/baseline_quantiles.csv")
    baseline = baseline.loc[baseline.trait == "log_bilirubin_total"].sort_values("tau")
    assert len(baseline) == 45
    fig, ax = plt.subplots(figsize=(8.5, 3.6))
    axis_style(ax)
    ax.fill_between(baseline.q, 0., baseline.fhat, color=TEAL, alpha=.12)
    ax.plot(baseline.q, baseline.fhat, lw=2.3, color=TEAL, label="Stage 1 kernel density")
    ax.scatter(baseline.q, np.full(len(baseline), -.036), marker="|", s=72,
               color=ORANGE, lw=1.3, clip_on=False, zorder=4)
    rug_handle = Line2D([0], [0], ls="", marker="|", color=ORANGE, markersize=11,
                        label="45 empirical quantiles")
    ax.legend(handles=[ax.lines[0], rug_handle], loc="lower left", bbox_to_anchor=(0, 1.02),
              ncol=2, borderaxespad=0, frameon=False)
    ax.set(ylabel="Density", xlabel="Natural log of total bilirubin (µmol/L)",
           xlim=(baseline.q.min() - .045, baseline.q.max() + .045),
           ylim=(-.07, baseline.fhat.max() * 1.08))
    save(fig, folder / "dominance-distribution.svg")

    pcs = pd.read_csv(root / "06_traits/moments/pca_loadings.csv")
    pcs = pcs[(pcs.arm == "log_bilirubin_total") & pcs.pc.isin([1, 2])]
    selected_ids = ["rs11683974", "rs4149056"]
    selected = []
    for chunk in pd.read_csv(root / "01_data/lead_profiles/lead_profiles.csv", chunksize=3500):
        selected.append(chunk[(chunk.lead_set == "log_bilirubin_total_A_deltamu")
                               & chunk.snp_id.isin(selected_ids)])
    profiles = pd.concat(selected).set_index("snp_id")
    fig, (a, b) = plt.subplots(2, 1, sharex=True, figsize=(8.5, 6.1))
    fig.subplots_adjust(hspace=.72)
    for ax in [a, b]:
        axis_style(ax)
        tau_axis(ax)
    a.set_xlabel("")
    for pc, color, style in [(1, TEAL, "-"), (2, ORANGE, "--")]:
        vals = pcs.loc[pcs.pc == pc].sort_values("tau")
        a.plot(100 * vals.tau, vals.loading_tau, color=color, lw=2.3, ls=style,
               label=f"PC{pc} loading")
    a.axhline(0, color="#93a5a2", lw=.8)
    a.set_ylabel("Quantile loading")
    legend(a)
    for snp, locus, color, style in [(selected_ids[0], "UGT1A region", TEAL, "-"),
                                    (selected_ids[1], "SLCO1B1", ORANGE, "--")]:
        vals = profiles.loc[snp].filter(regex="^beta_tau_")
        percentiles = np.array([100 * float(col.removeprefix("beta_tau_")) for col in vals.index])
        b.plot(percentiles, vals.astype(float), color=color, ls=style, lw=2.3,
               label=f"{locus} · {snp}")
    b.set_ylabel("Per-allele log effect")
    legend(b)
    save(fig, folder / "dominance-profiles.svg")
    captions(folder, "dominance",
        "UK Biobank pooled log total bilirubin. The density line connects the released Stage 1 kernel estimates at the 45 empirical quantiles, spanning the 2nd to 98th percentile. The rug shows where those quantiles fall on the measured scale.",
        "Top, empirical PC1 and PC2 loadings for log bilirubin, mapped from whitened space back to quantile units. Bottom, observed Stage 1 effects per trait-increasing allele for rs11683974 (T, UGT1A region) and rs4149056 (C, SLCO1B1). The UGT1A-region lead has a steeper upper-tail profile. The dominance association reported in Table 1 was tested separately in participant data.")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paper_repo", nargs="?", default=os.getenv("GMOQ_PAPER_REPO"),
                        help="checkout of gushamilton/gmoq-paper-code")
    parser.add_argument("--out", type=Path,
                        default=Path(__file__).resolve().parents[1] / "figures")
    args = parser.parse_args()
    if not args.paper_repo:
        parser.error("Supply the paper repository directory or GMOQ_PAPER_REPO.")
    root = Path(args.paper_repo) / "results"
    args.out.mkdir(parents=True, exist_ok=True)
    hurdle(args.out)
    tobit(root, args.out)
    dominance(root, args.out)


if __name__ == "__main__":
    main()
