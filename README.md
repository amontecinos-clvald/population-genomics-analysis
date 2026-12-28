# Population genomics analysis

Reproducible benchmark for population structure, ancestry estimation and genetic differentiation using independently generated diploid SNPs.

## Demonstration design

84 samples: 24 per parental population (POP_A, POP_B, POP_C), plus 12 admixed individuals. 1,500 independent, deliberately ancestry-informative polymorphic markers. Random seed 492781. No original biological sequences or unpublished data are distributed.

## Results observed on Linux

| Metric | Result |
|---|---:|
| PCA PC1 + PC2 | 60.67% |
| ADMIXTURE CV K=2 | 0.74369 |
| ADMIXTURE CV K=3 | 0.52774 |
| ADMIXTURE CV K=4 | 0.57750 |
| K=3 ancestry mean absolute error | 0.011485 |
| Hudson FST (pairwise) | 0.5755–0.5762 |

![PCA](evidence/pca.svg)

![Ancestry](evidence/ancestry_comparison.svg)

The lowest CV error occurs at K=3, consistent with the simulation design. Cluster labels were matched to known ancestry by minimizing squared error over permutations. All six recorded stages passed. The synthetic model deliberately exaggerates structure; results are not empirical estimates or general performance guarantees.

## Reproduce

Requirements: Python 3, Conda, environments named `R` (base R), `plink` (PLINK 1.9), and `admixture` (ADMIXTURE 1.3). Use your own environment parent path; ensure `conda` is an executable on PATH. No installation or network access is performed by the script.

```bash
python3 scripts/population_benchmark.py --self-test
python3 scripts/population_benchmark.py --env-root /path/to/conda/envs --out results --threads 4
```

The script generates all inputs on demand, including VCF and R code, and archives evidence. The public copy labels assayed markers correctly and caps PLINK workspace at 1024 MB; the external run was performed before these two presentation/resource changes.

## Evidence and limitations

See [stage status](evidence/stage_status.tsv), [CV](evidence/cv_errors.tsv), [ancestry](evidence/ancestry_truth_K3.tsv), [within populations](evidence/within_population.tsv), [between populations](evidence/between_population.tsv), and [simulation](evidence/simulation.json). All-site nucleotide diversity and divergence cannot be estimated from these ascertained SNPs. No LD, missingness, or model of demographic history is simulated. LEA and invariant-site estimators are not demonstrated in this release.

## References

- Alexander DH, Novembre J, Lange K (2009). Fast model-based estimation of ancestry in unrelated individuals. *Genome Research*, 19, 1655–1664. https://doi.org/10.1101/gr.094052.109
- Chang CC et al. (2015). Second-generation PLINK. *GigaScience*, 4, 7. https://doi.org/10.1186/s13742-015-0047-8
- Bhatia G et al. (2013). Estimating and interpreting FST: the impact of rare variants. *Genome Research*, 23, 1514–1521. https://doi.org/10.1101/gr.154831.113

Collaborative research and bioinformatics development by Alejandro Montecinos and María Fernanda Torres Cárcamo. Public distribution subject to their review and approval.
