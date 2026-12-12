# Gambia_Population_Genetics
# Fine-scale population structure and candidate selection signals among ethnolinguistic groups in The Gambia

## Overview

The Gambia hosts several ethnolinguistic groups and has been the setting for many population-based studies of infectious disease. This repository contains the scripts used to:

1. merge and quality-control genome-wide genotype data from the Gambian Genome Variation Project (GGVP) and MalariaGEN;
2. describe population structure with PCA, ADMIXTURE, pairwise FST and haplotype-based methods (IBD sharing and ChromoPainter/fineSTRUCTURE);
3. scan for candidate regions of differentiation and selection (pcadapt, hapFLK, iHS, XP-EHH, iSAFE and BetaScan2); and
4. produce the figures and tables in the manuscript.

The selection analyses are exploratory and based on array genotypes. 


| Dataset | Source | Access |

MalariaGEN severe malaria study (Gambia, n ≈ 5,500) | European Genome-phenome Archive | [EGA accession: ];
Gambian Genome Variation Project (GGVP, n = 505) | 1000 Genomes FTP and MalariaGEN data package | https://malariagen.net/data_package/gambian-genome-variation-project-open-access-data/ 
## Repository structure

```
.
├── README.md
├── LICENSE
├── environment.yml            # conda environment (software versions)
├── config/
│   └── config.yaml            # paths, thresholds, sample lists
├── metadata/
│   ├── sample_ethnicity.tsv   # sample ID, self-reported ethnicity, source (no personal data)
│   └── README_metadata.md
├── scripts/
│   ├── 01_merge_qc.sh                # PLINK 2.0 / bcftools merging and QC
│   ├── 02_relatedness.sh             # relatedness filtering
│   ├── 03_pca.sh                     # PCA
│   ├── 04_admixture.sh               # ADMIXTURE (K = 2-10) and cross-validation
│   ├── 05_fst.sh                     # pairwise FST
│   ├── 06_phasing.sh                 # phasing with 1000 Genomes reference
│   ├── 07_ibd.sh                     # refinedIBD, EMIBD9
│   ├── 08_chromopainter_finestructure.sh
│   ├── 09_pcadapt.R
│   ├── 10_hapflk.sh
│   ├── 11_selscan_ihs_xpehh.sh
│   ├── 12_isafe.sh
│   ├── 13_betascan2.sh
│   └── 14_annotation_enrichment.R # gene annotation, eQTL look-up, GO enrichment
├── figures/
│   └── make_figures.R # figure scripts
├── results/                   # summary tables only (no individual-level data)
└── docs/
    └── supplementary_methods.md

```

## Workflow

1. **Merge and QC.** Variants were removed if call rate < 95%, Hardy-Weinberg P < 1×10⁻⁶, MAF < 1%, or if palindromic (A/T, C/G) in the array data. Samples with missing ethnicity and related individuals were excluded, leaving 4,586 unrelated individuals.
2. **Structure.** PCA, ADMIXTURE (cross-validation error for each K in `results/`), pairwise FST (Hudson and Weir-Cockerham estimators).
3. **Representative individuals.** Ethnic-representative individuals were selected using ADMIXTURE membership at K = 4 (threshold sensitivity checked at ≥ 50%), then randomly sampled within each group for the haplotype-based analyses.
4. **Haplotype-based analyses.** Phasing, IBD detection and inbreeding estimates, and ChromoPainter/fineSTRUCTURE.
5. **Selection scans.** pcadapt, hapFLK, iHS, XP-EHH, iSAFE and BetaScan2, with empirical percentile thresholds. Candidate regions were annotated and tested for enrichment.
6. **Figures and tables.** `figures/make_figures.R` regenerates the manuscript figures from the summary files in `results/`.

