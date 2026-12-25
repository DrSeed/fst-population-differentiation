# Fst Population Differentiation

> Fst has one definition and four common estimators. On the same genotypes they disagree by a factor of three.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated genotypes by `demo.py`: four estimators against a known true Fst, what happens to each as sample size shrinks, and why per-SNP Fst depends on allele frequency.

## Why This Exists

Fst is the share of genetic variance that sits between populations rather than within them. It appears in every population-structure section of every paper, usually as a single number with no estimator named. The number depends on which estimator you used, how many individuals you sampled and which SNPs you kept — and here, where the truth is known by construction, you can see by how much.

## How It Works

| Function | What it does |
|----------|--------------|
| `simulate_populations` | Balding-Nichols: ancestral frequency p, then each population draws from Beta with mean p and variance F·p(1-p), so Fst = F exactly |
| `_hudson_terms` | Per-SNP numerator and denominator, including the sampling correction p(1-p)/(n-1) |
| `fst_ratio_of_averages` | Sum numerators, sum denominators, divide once (Hudson) |
| `fst_average_of_ratios` | Per-SNP Fst, then averaged — the intuitive version |
| `weir_cockerham_fst` | The a/b/c variance components of Weir & Cockerham (1984) |
| `per_snp_fst` | Single-SNP values, for the frequency-dependence panel |

## Results

5,000 SNPs, 50 individuals per population, 5 replicates:

| True Fst | Hudson | Weir & Cockerham | average of ratios | no sampling correction |
|----------|--------|------------------|-------------------|------------------------|
| 0.005 | 0.0050 | 0.0049 | 0.0047 | 0.0150 |
| 0.02  | 0.0202 | 0.0201 | 0.0187 | 0.0300 |
| 0.05  | 0.0503 | 0.0502 | 0.0443 | 0.0598 |
| 0.10  | 0.1009 | 0.1008 | 0.0831 | 0.1099 |
| 0.20  | 0.1990 | 0.1989 | 0.1478 | 0.2070 |

Hudson and Weir & Cockerham agree to three decimals when sample sizes match — the known result, and a check that both are implemented correctly. Averaging per-SNP ratios is 26% low at Fst = 0.20. Dropping the sampling correction is 3x high at Fst = 0.005.

Sample size, at a true Fst of 0.05:

| Individuals per population | Hudson | Weir & Cockerham | no sampling correction |
|----------------------------|--------|------------------|------------------------|
| 5   | 0.0499 | 0.0380 | 0.1449 |
| 10  | 0.0487 | 0.0460 | 0.0963 |
| 25  | 0.0493 | 0.0489 | 0.0683 |
| 50  | 0.0495 | 0.0494 | 0.0590 |
| 250 | 0.0508 | 0.0508 | 0.0527 |

With five individuals per population, the uncorrected estimator reports 0.145 for a true 0.05. Nothing about the populations changed; the frequencies were simply estimated from ten alleles each, and the noise in that estimate looks exactly like differentiation.

Per-SNP Fst against minor allele frequency, at a true Fst of 0.10:

| MAF | mean per-SNP Fst | highest in the bin | SNPs |
|-----|------------------|--------------------|------|
| 0.00-0.02 | 0.008 | 0.035 | 988 |
| 0.02-0.05 | 0.029 | 0.096 | 1,173 |
| 0.05-0.10 | 0.053 | 0.196 | 1,983 |
| 0.10-0.20 | 0.078 | 0.392 | 3,774 |
| 0.20-0.30 | 0.095 | 0.579 | 3,914 |
| 0.30-0.50 | 0.104 | 0.823 | 7,772 |

Every one of those SNPs was simulated with the same Fst = 0.10. A SNP at 1% frequency cannot reach 0.10, because the maximum possible frequency difference between two populations is bounded by the overall frequency. Rare variants are not less differentiated — they are less *able* to look differentiated.

## When NOT to Use This

- **Comparing Fst across studies.** Different MAF filters alone will change the answer, as the last table shows. Fst is comparable only within one SNP ascertainment.
- **Unequal sample sizes.** Hudson and Weir & Cockerham diverge there, and this `weir_cockerham_fst` assumes equal sizes.
- **Per-SNP outlier scans.** A single-SNP Fst is extremely noisy and frequency-dependent. Scan in windows and compare against the genome-wide distribution.
- **Reading it as a time since split.** Fst depends on the split time *and* the effective population sizes since. Two populations with the same Fst need not have separated at the same time.

## The Uncomfortable Truth

Low Fst between two groups is often reported as evidence that they are barely differentiated. Half the time it is evidence that the SNP panel was dominated by rare variants, or that each group had twelve samples. The estimator that is wrong in the alarming direction — no sampling correction, which turns 0.05 into 0.145 at n = 5 — is also the one you get by writing the textbook definition straight into code.

## Further Reading

- Weir B. S. & Cockerham C. C. "Estimating F-statistics for the analysis of population structure." Evolution (1984).
- Hudson R. R., Slatkin M. & Maddison W. P. "Estimation of levels of gene flow from DNA sequence data." Genetics (1992).
- Balding D. J. & Nichols R. A. "A method for quantifying differentiation between populations at multi-allelic loci and its implications for investigating identity and paternity." Genetica (1995).
- Bhatia G., Patterson N., Sankararaman S. & Price A. L. "Estimating and interpreting Fst: the impact of rare variants." Genome Research (2013).
