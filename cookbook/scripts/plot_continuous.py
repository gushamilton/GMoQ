"""Rebuild the continuous-model cookbook figures from released aggregate data.

Usage: python scripts/plot_continuous.py --paper /path/to/gmoq-paper-code
Dependencies: numpy, pandas, scipy, matplotlib.

Paper data release: gushamilton/gmoq-paper-code at
031aae98736aeffd4ab1da8d457d2a9ac5c367bd. Individual functions name their
aggregate inputs. The vQTL teaching simulation uses the published variance
coefficient from gushamilton/GMoQ (166635d), docs/examples/1kg_chr22/02_simulate.R.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from scipy.stats import lognorm, norm, skewnorm

TEAL = "#165e60"
RUST = "#b8552e"
OCHRE = "#967629"
SLATE = "#536977"
INK = "#28404a"
GRID = "#dce4e2"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 12,
    "axes.labelsize": 12.5, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": SLATE, "ytick.color": SLATE,
    "xtick.labelsize": 10.5, "ytick.labelsize": 10.5,
    "axes.edgecolor": "#9aaca9", "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.fontsize": 10.5, "legend.frameon": False,
    "svg.fonttype": "none", "svg.hashsalt": "gmoq-cookbook",
    "lines.solid_capstyle": "round",
})


def canvas(xlabel, ylabel):
    fig, ax = plt.subplots(figsize=(7.0, 3.7))
    fig.subplots_adjust(left=0.15, right=0.98, bottom=0.19, top=0.82)
    ax.set_xlabel(xlabel, labelpad=7)
    ax.set_ylabel(ylabel, labelpad=6)
    ax.grid(axis="y", color=GRID, linewidth=0.75)
    ax.set_axisbelow(True)
    ax.tick_params(length=3, pad=4)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    return fig, ax


def legend(ax, ncol=2):
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.025),
              borderaxespad=0, ncol=ncol, handlelength=1.9,
              columnspacing=1.5, handletextpad=0.5, labelspacing=0.6)


def rug(ax, quantiles):
    """Draw 45 short marks at the phenotype values corresponding to the grid."""
    ax.vlines(quantiles, 0, 0.055, transform=ax.get_xaxis_transform(),
              linewidth=1.0, color=INK, zorder=5)
    ax.set_ylim(bottom=0)


def percentile_axis(ax):
    ax.set_xlim(0, 100)
    ax.set_xticks([2, 25, 50, 75, 98])


def save(fig, out, slug, suffix):
    fig.savefig(out / f"{slug}-{suffix}.svg", facecolor="white", metadata={"Date": None})
    plt.close(fig)


def captions(out, slug, distribution, profiles):
    (out / f"{slug}-captions.json").write_text(
        json.dumps({"distribution": distribution, "profiles": profiles},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


def normal_mixture(results, out):
    slug = "normal-mixture"
    hist = pd.read_csv(results / "03_testosterone/recovery/phenotype_histograms.csv")
    hist = hist.query("phenotype == 'testosterone' and group == 'all'").dropna(subset=["density"])
    weights = pd.read_csv(results / "02_mixtures/stage2_mixtures/weight_density.csv")
    weights = weights.query("fit == 'testosterone'").sort_values("tau")
    fig, ax = canvas("Log testosterone (nmol/L before log)", "Density")
    edges = np.r_[hist.bin_lower.to_numpy(), hist.bin_upper.iloc[-1]]
    ax.stairs(hist.density, edges, color=TEAL, facecolor="#c0d9d3",
              linewidth=1.4, fill=True, label="Observed histogram")
    ax.scatter(weights.q_tau, weights.f_kde, s=10, color=RUST, zorder=3,
               label="Stage 1 density estimates")
    rug(ax, weights.q_tau)
    ax.margins(x=0.015)
    legend(ax)
    save(fig, out, slug, "distribution")

    prof = pd.read_csv(results / "03_testosterone/recovery/exemplar_profiles.csv")
    prof = prof.query("weight_design == 'hybrid' and arm == 'testosterone'")
    fig, ax = canvas("Phenotype percentile", "Effect on log testosterone")
    ax.axhline(0, color=SLATE, linewidth=0.8, linestyle=":")
    for snp, color in [("rs11166576", TEAL), ("rs7097461", RUST)]:
        d = prof.loc[prof.snp_id == snp].sort_values("tau")
        x = 100 * d.tau
        ax.scatter(x, d.beta_stage1, s=13, color=color, zorder=3, label=snp)
        ax.plot(x, d.fitted_total, color=color, linewidth=1.8)
    percentile_axis(ax)
    legend(ax)
    save(fig, out, slug, "profiles")
    captions(out, slug,
        "Observed UK Biobank distribution of log testosterone in 399,710 participants. "
        "Ticks mark the 45 pooled quantiles. Dots show the Stage 1 kernel density at each quantile. "
        "Only finite histogram bins are displayed.",
        "Dots are the observed per-allele Stage 1 estimates. Lines are Stage 2 fits from the paper’s "
        "hybrid-weighted skew-normal mixture. The location effect is concentrated in the lower component for rs11166576 "
        "and in the upper component for rs7097461. The tall median spike reflects the fitted membership contribution in the low-density gap.")


def hidden_subgroup(results, out):
    slug = "hidden-subgroup"
    params = pd.read_csv(results / "07_hba1c/mixture/mixture_params.csv").query("fit == 'sn2_all'")
    weights = pd.read_csv(results / "07_hba1c/mixture/weight_density.csv")
    weights = weights.query("mixture == 'sn2_all'").sort_values("tau")
    fig, ax = canvas("Log HbA1c (mmol/mol before log)", "Density")
    x = np.linspace(3.06, 4.53, 700)
    for row in params.itertuples():
        curve = row.weight * skewnorm.pdf(x, row.alpha, loc=row.xi, scale=row.omega)
        color = TEAL if row.component == "lower" else RUST
        ax.fill_between(x, curve, 0, color=color, alpha=0.15, linewidth=0)
        ax.plot(x, curve, color=color, linewidth=2.2,
                label=f"{row.component.title()} ({100 * row.weight:.1f}%)")
    ax.scatter(weights.q_tau, weights.f_kde, s=11, color=INK, label="Pooled KDE", zorder=4)
    rug(ax, weights.q_tau)
    ax.margins(x=0.005)
    legend(ax, ncol=3)
    save(fig, out, slug, "distribution")

    prof = pd.read_csv(results / "07_hba1c/skew_diabetes/profiles.csv")
    prof = prof.query("analysis == 'all_participants_log'")
    fig, ax = canvas("Phenotype percentile", "Effect on log HbA1c")
    for snp, gene, color in [("rs7903146", "TCF7L2", RUST), ("rs1046917", "FN3KRP", TEAL)]:
        d = prof.loc[prof.snp_id == snp].sort_values("tau")
        x = 100 * d.tau
        ax.fill_between(x, d.beta - 1.96 * d.se_pooled, d.beta + 1.96 * d.se_pooled,
                        color=color, alpha=0.15, linewidth=0)
        ax.plot(x, d.beta, color=color, linewidth=1.85, marker=".", markersize=3,
                label=f"{gene} · {snp}")
    percentile_axis(ax)
    ax.axhline(0, linewidth=0.8, color=SLATE, linestyle=":")
    legend(ax)
    save(fig, out, slug, "profiles")
    captions(out, slug,
        "Weighted component densities from the two-component skew-normal fit to UK Biobank log HbA1c "
        "(441,144 participants). Dots show the pooled Stage 1 kernel density estimate. Ticks mark the "
        "45 empirical quantiles. Both components contribute near the main peak.",
        "Observed log-HbA1c profiles for the TCF7L2 lead and its matched comparison variant at FN3KRP. "
        "The TCF7L2 effect rises sharply in the upper tail. Shading gives pointwise 95% intervals "
        "from the released pooled standard errors.")


def log_normal(results, out):
    slug = "log-normal"
    model = pd.read_csv(results / "05_bmi/model_profiles/baseline.csv")
    model = model.query("baseline == 'lognormal'").sort_values("tau")
    emp = pd.read_csv(results / "01_data/baseline_quantiles/baseline_quantiles.csv")
    emp = emp.query("trait == 'bmi'").sort_values("tau")
    fig, ax = canvas("BMI (kg/m²)", "Density")
    x = np.linspace(15.1, 48, 500)
    fitted = lognorm.pdf(x, s=model.sdlog.iloc[0], scale=np.exp(model.meanlog.iloc[0]))
    ax.fill_between(x, 0, fitted, color=TEAL, alpha=0.13)
    ax.plot(x, fitted, linewidth=2.2, color=TEAL, label="Log-normal fit")
    ax.scatter(emp.q, emp.fhat, color=RUST, s=16, label="Stage 1 density estimates", zorder=3)
    ax.margins(x=0.01)
    rug(ax, emp.q)
    legend(ax)
    save(fig, out, slug, "distribution")

    # Same normalisation as figures/fig4_bmi_models.R, panel c.
    prof = pd.read_csv(results / "01_data/lead_profiles/lead_profiles.csv",
                       usecols=lambda col: col == "lead_set" or col.startswith("beta_tau_"))
    prof = prof.query("lead_set == 'log_bmi_A_regenie'")
    assert len(prof) == 639
    beta = prof.filter(regex=r"^beta_tau_")
    taus = np.asarray([float(col.removeprefix("beta_tau_")) for col in beta])
    normalised = beta.to_numpy() / beta.mean(axis=1).to_numpy()[:, None]
    low, med, high = np.quantile(normalised, [0.25, 0.5, 0.75], axis=0)
    fig, ax = canvas("Phenotype percentile", "Relative effect on log BMI")
    ax.fill_between(taus * 100, low, high, color=TEAL, alpha=0.16, linewidth=0, label="Middle 50%")
    ax.plot(taus * 100, med, color=TEAL, linewidth=2.3, label="Median lead")
    ax.axhline(1, color=RUST, linestyle="--", linewidth=1.6, label="Proportional model")
    percentile_axis(ax)
    legend(ax, ncol=3)
    save(fig, out, slug, "profiles")
    captions(out, slug,
        "The log-normal curve was fitted to UK Biobank BMI (461,320 participants). The 45 ticks mark "
        "the observed raw-scale quantiles. The dots are the released kernel density estimates at those values.",
        "At each log-BMI percentile, the line shows the median across the 639 UK Biobank lead variants. "
        "Each profile was divided by its own average quantile effect, as in Figure 4c. The band spans the "
        "middle half of the leads. A purely proportional raw-BMI effect is flat on this scale.")


def variance_qtl(out):
    slug = "variance-qtl"
    rng = np.random.default_rng(20261127)
    allele_frequency = 0.30
    variance_effect = 0.30
    g = rng.binomial(2, allele_frequency, 20000)
    # One-locus teaching analogue of docs/examples/1kg_chr22/02_simulate.R.
    # Its centred-genotype construction keeps the marginal variance at one.
    variance = 1 + variance_effect * (g - 2 * allele_frequency)
    y = rng.normal(0, np.sqrt(variance))
    taus = np.round(np.linspace(0.02, 0.98, 45), 3)
    q = np.quantile(y, taus, method="median_unbiased")
    fig, ax = canvas("Simulated phenotype (standardised units)", "Density")
    ax.hist(y, bins=np.linspace(-4.5, 4.5, 70), weights=np.ones_like(y) / len(y)
            / (9 / 69), color="#d5e1de", edgecolor="white", linewidth=0.35,
            label="Pooled sample")
    x = np.linspace(-4.5, 4.5, 500)
    for dose, color in [(0, TEAL), (2, RUST)]:
        sd = np.sqrt(1 + variance_effect * (dose - 2 * allele_frequency))
        ax.plot(x, norm.pdf(x, scale=sd), color=color, linewidth=2.0,
                label=f"{dose} effect alleles")
    rug(ax, q)
    ax.margins(x=0.002)
    legend(ax, ncol=3)
    save(fig, out, slug, "distribution")

    fig, ax = canvas("Phenotype percentile", "Expected quantile effect")
    # First-order expected SNP slopes for the package's mean/variance W, at sd = 1.
    spread = variance_effect * norm.ppf(taus) / 2
    ax.axhline(0, color=SLATE, linewidth=0.8, linestyle=":")
    ax.plot(100 * taus, np.full(45, 0.25), color=SLATE, linestyle="--", linewidth=1.8, label="Shift only")
    ax.plot(100 * taus, spread, color=RUST, linewidth=2.2, label="Spread only")
    ax.plot(100 * taus, 0.25 + spread, color=TEAL, linewidth=2.2, label="Shift + spread")
    percentile_axis(ax)
    legend(ax, ncol=3)
    save(fig, out, slug, "profiles")
    captions(out, slug,
        "Simulated pooled phenotype for 20,000 people with effect-allele frequency 0.30. The variance "
        "increases by 0.30 per allele, using the coefficient from the package’s chromosome 22 example. "
        "Curves show the genotype-specific densities for zero and two copies. The 45 ticks are pooled sample quantiles.",
        "Model-predicted slopes on a normal baseline with unit variance. A mean effect of +0.25 shifts "
        "each quantile equally. A variance effect of +0.30 opens the tails in opposite directions. "
        "These are first-order Stage 2 profiles evaluated on the 45-quantile grid.")


def lung_function(paper, out):
    """Plot the Stage 1 baseline, single-lead projection, and Figure 7c data."""
    data = paper / "results/01_data"
    trait = "fev1_fvc_ratio"
    variant = "rs12914385"
    baseline = pd.read_csv(data / "baseline_quantiles/baseline_quantiles.csv")
    baseline = baseline.loc[baseline.trait == trait].sort_values("tau")
    q = 100 * baseline.q.to_numpy()
    density = baseline.fhat.to_numpy() / 100
    fig, ax = canvas("FEV1/FVC (%)", "Density per percentage point")
    ax.fill_between(q, 0, density, color=TEAL, alpha=0.12)
    ax.plot(q, density, color=TEAL, linewidth=1.5)
    ax.scatter(q, density, s=12, color=TEAL, label="Stage 1 density at the 45 quantiles")
    rug(ax, q)
    legend(ax)
    save(fig, out, "variance-qtl", "lung-baseline")

    leads = pd.read_csv(data / "lead_profiles/lead_profiles.csv",
                        usecols=lambda k: k in ("snp_id", "lead_set") or k.startswith("beta_tau_"))
    lead = leads.loc[(leads.lead_set == trait + "_A_deltamu") & (leads.snp_id == variant)]
    beta = lead.filter(regex=r"^beta_tau_")
    tau = np.array([float(col.removeprefix("beta_tau_")) for col in beta])
    assert len(lead) == 1 and np.allclose(tau, baseline.tau)
    effect = 100 * beta.iloc[0].to_numpy()
    # The location and variance columns span 1 and the normal quantile.
    design = np.column_stack((np.ones_like(tau), norm.ppf(tau)))
    fitted = design @ np.linalg.lstsq(design, effect, rcond=None)[0]
    fig, ax = canvas("Percentile of pooled FEV1/FVC", "Effect per C allele\n(percentage points)")
    ax.axhline(0, color=SLATE, linewidth=0.8, linestyle=":")
    ax.scatter(100 * tau, effect, color=TEAL, s=18, zorder=3, label="Observed · rs12914385")
    ax.plot(100 * tau, fitted, color=RUST, linewidth=2, label="Location–scale fit")
    percentile_axis(ax)
    legend(ax)
    save(fig, out, "variance-qtl", "lung-profile")

    panels = pd.read_csv(paper / "paper_assets/fig7_hidden_biology_source.csv")
    smoking = panels.loc[panels.panel == "c"]
    lead = smoking.loc[smoking.snp_id == variant].iloc[0]
    other = smoking.loc[smoking.snp_id != variant]
    fig, ax = canvas("Genotype × ever-smoking interaction (z)", "G-MoQ PC2 score")
    ax.axhline(0, color=SLATE, linewidth=0.8, linestyle=":")
    ax.axvline(0, color=SLATE, linewidth=0.8, linestyle=":")
    ax.scatter(other.x, other.y, color=TEAL, alpha=0.55, s=13, linewidths=0,
               label=f"Other lead variants (n = {len(other)})")
    ax.scatter(lead.x, lead.y, color=RUST, s=45, zorder=4, label="rs12914385 · CHRNA3/CHRNA5")
    ax.margins(x=0.07, y=0.12)
    legend(ax)
    save(fig, out, "variance-qtl", "smoking")


def introductory_hba1c_profile(results, out):
    """Plot all 45 observed Stage 1 effects for the worked SNP in G-MoQ 101."""
    profiles = pd.read_csv(results / "07_hba1c/skew_diabetes/profiles.csv")
    lead = profiles.loc[(profiles.analysis == "all_participants_log")
                        & (profiles.snp_id == "rs7903146")].sort_values("tau")
    assert len(lead) == lead.tau.nunique() == 45
    x = 100 * lead.tau.to_numpy()
    effect = lead.beta.to_numpy()
    margin = 1.96 * lead.se_pooled.to_numpy()

    fig, ax = canvas("Percentile of HbA1c in the study population",
                     "Change in log HbA1c\nper additional T allele")
    ax.set_title("One SNP across 45 percentiles", loc="left", fontweight="bold", pad=11)
    ax.fill_between(x, effect - margin, effect + margin, color=TEAL, alpha=0.17,
                    linewidth=0)
    ax.axhline(0, color=SLATE, linestyle=":", linewidth=0.9)
    ax.plot(x, effect, color=TEAL, linewidth=1.3, marker="o", markersize=3.2)
    percentile_axis(ax)
    for percentile, label, position in [(50, "Median", (36, 0.027)),
                                        (98, "98th percentile", (64, 0.062))]:
        value = lead.loc[np.isclose(x, percentile), "beta"].item()
        ax.scatter(percentile, value, color=RUST, edgecolor="white", linewidth=0.8,
                   s=45, zorder=4)
        ax.annotate(f"{label}  +{value:.4f}", xy=(percentile, value), xytext=position,
                    fontsize=10.5, color=INK, va="center",
                    arrowprops=dict(arrowstyle="-", color=SLATE, lw=0.9, shrinkB=5))
    save(fig, out, "methods", "hba1c-quantile-profile")


def hba1c_loadings(results, out):
    loadings = pd.read_csv(results / "06_traits/moments/pca_loadings.csv")
    fig, ax = canvas("Phenotype percentile", "Loading on log-HbA1c scale")
    ax.axhline(0, color=SLATE, linewidth=0.8, linestyle=":")
    for pc, color in [(1, TEAL), (2, RUST), (3, OCHRE)]:
        values = loadings.loc[(loadings.arm == "log_hba1c") & (loadings.pc == pc)].sort_values("tau")
        ax.plot(100 * values.tau, values.loading_tau, label=f"PC{pc}", color=color, linewidth=2.1)
    percentile_axis(ax)
    legend(ax, ncol=3)
    save(fig, out, "hidden-subgroup", "loadings")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", required=True, type=Path, help="gmoq-paper-code checkout")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1] / "figures")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    results = args.paper / "results"
    normal_mixture(results, args.out)
    hidden_subgroup(results, args.out)
    hba1c_loadings(results, args.out)
    introductory_hba1c_profile(results, args.out)
    log_normal(results, args.out)
    variance_qtl(args.out)
    lung_function(args.paper, args.out)


if __name__ == "__main__":
    main()
