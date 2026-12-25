"""Simulate two populations with a known Fst and compare estimators.
Writes figures/demo.png and results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from fst import (simulate_populations, fst_ratio_of_averages,
                 fst_average_of_ratios, weir_cockerham_fst, per_snp_fst,
                 minor_allele_frequency)

SEED = 31
N_SNPS = 5000
TRUE_FST = [0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20]
SAMPLE_SIZES = [5, 10, 25, 50, 100, 250]
N_REPS = 5


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows = []
    for fst in TRUE_FST:
        for rep in range(N_REPS):
            counts, n_alleles, _ = simulate_populations(rng, N_SNPS, 50, fst)
            rows.append(dict(
                true_fst=fst, n_individuals=50, rep=rep,
                hudson=fst_ratio_of_averages(counts, n_alleles),
                average_of_ratios=fst_average_of_ratios(counts, n_alleles),
                uncorrected=fst_ratio_of_averages(counts, n_alleles, False),
                weir_cockerham=weir_cockerham_fst(counts, n_alleles)))
    acc = pd.DataFrame(rows).groupby("true_fst", as_index=False).mean(numeric_only=True)

    rows = []
    for n in SAMPLE_SIZES:
        for rep in range(N_REPS):
            counts, n_alleles, _ = simulate_populations(rng, N_SNPS, n, 0.05)
            rows.append(dict(
                n_individuals=n, true_fst=0.05, rep=rep,
                hudson=fst_ratio_of_averages(counts, n_alleles),
                uncorrected=fst_ratio_of_averages(counts, n_alleles, False),
                weir_cockerham=weir_cockerham_fst(counts, n_alleles)))
    size = pd.DataFrame(rows).groupby("n_individuals", as_index=False).mean(numeric_only=True)

    # Per-SNP Fst against allele frequency, at a true Fst of 0.10.
    counts, n_alleles, _ = simulate_populations(rng, 20000, 100, 0.10, maf_min=0.01)
    snp = pd.DataFrame(dict(maf=minor_allele_frequency(counts, n_alleles),
                            fst=per_snp_fst(counts, n_alleles))).dropna()
    maf_bins = pd.cut(snp.maf, [0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5])
    by_maf = (snp.groupby(maf_bins, observed=True)
                 .agg(mean_fst=("fst", "mean"), max_fst=("fst", "max"),
                      n_snps=("fst", "size")).reset_index())
    by_maf["maf"] = by_maf["maf"].astype(str)

    pd.concat([acc.assign(table="accuracy"), size.assign(table="sample_size"),
               by_maf.assign(table="fst_by_maf")],
              ignore_index=True).to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    ax = axes[0]
    ax.plot(acc.true_fst, acc.hudson, "o-", label="Hudson (ratio of averages)")
    ax.plot(acc.true_fst, acc.weir_cockerham, "^-", label="Weir & Cockerham")
    ax.plot(acc.true_fst, acc.average_of_ratios, "s-", label="average of per-SNP ratios")
    ax.plot(acc.true_fst, acc.uncorrected, "d-", label="no sampling correction")
    ax.plot(TRUE_FST, TRUE_FST, "k--", lw=1, label="truth")
    ax.set_xlabel("True Fst")
    ax.set_ylabel("Estimated Fst")
    ax.set_title("50 individuals per population")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1]
    ax.plot(size.n_individuals, size.hudson, "o-", label="Hudson")
    ax.plot(size.n_individuals, size.weir_cockerham, "^-", label="Weir & Cockerham")
    ax.plot(size.n_individuals, size.uncorrected, "d-", label="no sampling correction")
    ax.axhline(0.05, color="k", ls="--", lw=1, label="truth (0.05)")
    ax.set_xscale("log")
    ax.set_xlabel("Individuals sampled per population")
    ax.set_ylabel("Estimated Fst")
    ax.set_title("Small samples invent differentiation")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[2]
    ax.scatter(snp.maf, snp.fst, s=3, alpha=0.12, color="grey")
    centres = [np.mean([i.left, i.right]) for i in by_maf["maf"].map(
        lambda s: pd.Interval(float(s.strip("(]").split(", ")[0]),
                              float(s.strip("(]").split(", ")[1])))]
    ax.plot(centres, by_maf.mean_fst, "o-", color="#C44E52", label="bin mean")
    ax.axhline(0.10, color="k", ls="--", lw=1, label="true Fst (0.10)")
    ax.set_xlabel("Minor allele frequency")
    ax.set_ylabel("Per-SNP Fst")
    ax.set_ylim(-0.1, 1.0)
    ax.set_title("Rare variants cannot show high Fst")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    fig.suptitle("Fst: same definition, four answers", fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(acc.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print()
    print(size.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print()
    print(by_maf.to_string(index=False, float_format=lambda v: f"{v:.4f}"))


if __name__ == "__main__":
    main()
