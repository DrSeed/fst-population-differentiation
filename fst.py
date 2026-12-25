"""Fst, and the three ways people compute it that do not agree.

Fst is the share of genetic variance that sits between populations rather than
within them. The definition is uncontroversial; the estimator is not. Small
samples inflate it, rare variants deflate it, and averaging per-SNP ratios
gives a different answer from a ratio of averages. All three effects are large
enough to change a conclusion.
"""
import numpy as np


def simulate_populations(rng, n_snps, n_individuals, fst, n_pops=2,
                         maf_min=0.05):
    """Balding-Nichols: draw an ancestral frequency p, then each population's
    frequency from Beta(p(1-F)/F, (1-p)(1-F)/F). That beta has mean p and
    variance F*p*(1-p), which is exactly what Fst = F means.

    Returns (allele_counts, n_alleles, ancestral_p) with counts shape
    (n_pops, n_snps).
    """
    anc = rng.uniform(maf_min, 1 - maf_min, size=n_snps)
    a = anc * (1 - fst) / fst
    b = (1 - anc) * (1 - fst) / fst
    freqs = rng.beta(a, b, size=(n_pops, n_snps))
    n_alleles = 2 * n_individuals
    counts = rng.binomial(n_alleles, freqs)
    return counts, n_alleles, anc


def _hudson_terms(counts, n_alleles, correct=True):
    """Per-SNP numerator and denominator of Hudson's Fst for two populations.

    The two subtracted terms are the sampling correction: with n alleles you
    over-estimate the squared frequency difference by p(1-p)/(n-1) in each
    population, whatever the truth is.
    """
    p1 = counts[0] / n_alleles
    p2 = counts[1] / n_alleles
    num = (p1 - p2) ** 2
    if correct:
        num = (num - p1 * (1 - p1) / (n_alleles - 1)
                   - p2 * (1 - p2) / (n_alleles - 1))
    den = p1 * (1 - p2) + p2 * (1 - p1)
    return num, den


def fst_ratio_of_averages(counts, n_alleles, correct=True):
    """Sum the numerators, sum the denominators, divide once. This is what
    Hudson, Slatkin & Maddison recommend and what Bhatia et al. re-derived."""
    num, den = _hudson_terms(counts, n_alleles, correct)
    ok = den > 0
    return float(num[ok].sum() / den[ok].sum())


def fst_average_of_ratios(counts, n_alleles, correct=True):
    """Compute Fst at every SNP, then average. Intuitive, and biased: SNPs with
    a tiny denominator contribute wild ratios."""
    num, den = _hudson_terms(counts, n_alleles, correct)
    ok = den > 0
    return float(np.mean(num[ok] / den[ok]))


def per_snp_fst(counts, n_alleles, correct=True):
    num, den = _hudson_terms(counts, n_alleles, correct)
    out = np.full(len(den), np.nan)
    ok = den > 0
    out[ok] = num[ok] / den[ok]
    return out


def weir_cockerham_fst(counts, n_alleles):
    """Weir & Cockerham's estimator for r equal-sized populations, assuming
    Hardy-Weinberg within each. Also a ratio of sums, over their a, b and c
    variance components."""
    r, n = counts.shape[0], n_alleles / 2.0      # populations, individuals each
    p = counts / n_alleles
    p_bar = p.mean(axis=0)
    s2 = ((p - p_bar) ** 2).sum(axis=0) / (r - 1)
    h_bar = (2 * p * (1 - p)).mean(axis=0)       # expected heterozygosity in pops
    a = s2 - (p_bar * (1 - p_bar) - (r - 1) / r * s2 - h_bar / 4) / (n - 1)
    b = n / (n - 1) * (p_bar * (1 - p_bar) - (r - 1) / r * s2
                       - (2 * n - 1) / (4 * n) * h_bar)
    c = h_bar / 2
    denom = (a + b + c).sum()
    return float(a.sum() / denom) if denom > 0 else np.nan


def minor_allele_frequency(counts, n_alleles):
    p = counts.sum(axis=0) / (counts.shape[0] * n_alleles)
    return np.minimum(p, 1 - p)
