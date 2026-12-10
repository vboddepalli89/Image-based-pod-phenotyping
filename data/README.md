# Input data

Place the following files in this folder before running the scripts. They are not tracked in git.

| File | Used by | Source |
| --- | --- | --- |
| `poddata/*.xlsx` (pod length, curvature, width and seeds per pod, 2022-23) | `01_descriptive_statistics.R` | Supplemental Table 1 |
| `Combined_BLUP_Results.csv` | `02_methods_comparison_fig2.Rmd` | Output of BLUP analysis (Supplemental Table 1 data) |
| `pod_morphological_traits_2224.csv` | `03_trait_blups.Rmd` | Supplemental Table 1 |
| `blues.csv _phenotype.txt`, `blues.csv _genotype.hmp.txt`, `blues.csv _genotype.txt` | `04_gwas_gapit_pipeline.Rmd` | Supplemental Table 3 and the genotype data on Figshare |
| `Final_GWAS_Summary_with_PVE_suggestive threshold.csv` | `04_gwas_gapit_pipeline.Rmd` (post-GWAS table) | Combined significant SNPs from all GWAS models |
| `pod.txt`, `blues.csv _phenotype.csv` | `05_gwas_sven_method.R` | Genotype data on Figshare (numeric format) and Supplemental Table 3 |
| `pod_blups.txt`, `pod_numerical.txt` | `06_rrblup_genomic_prediction.R` | Supplemental Table 5 and the genotype data on Figshare |
| `methods comparision_2.csv` | `s02_venn_diagram_figS2.R` | Supplemental Table 4 |

Genomic positions refer to the T2T Weilv-9 reference genome.
