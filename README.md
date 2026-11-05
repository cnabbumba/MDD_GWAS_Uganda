# MDD GWAS in Uganda — NeuroGAP rerun, meta-analysis and functional annotation

Genome-wide association study (GWAS) of lifetime major depressive disorder (MDD) in Ugandan
participants of the NeuroGAP-Psychosis study, with a meta-analysis across three Ugandan
cohorts (NeuroGAP, ED6, GPC) and functional annotation in FUMA (SNP2GENE, MAGMA, FLAMES).

This repository documents the **corrected rerun** of the analysis: from re-checking the
original work, through quality control, association testing in SAIGE, a sensitivity
analysis without relatives, the corrected meta-analysis, and FUMA/FLAMES annotation.

> **Data policy.** The repository contains code and summary documentation only. No genotypes,
> phenotypes, participant IDs or individual-level files are included; all analyses ran on the
> ilifu cluster and individual-level data never left it. Summary statistics are not included
> here (see [Data availability](#data-availability)).

---

## Contents

1. [Why the analysis was rerun](#1-why-the-analysis-was-rerun)
2. [Workflow at a glance](#2-workflow-at-a-glance)
3. [Repository layout](#3-repository-layout)
4. [Step 0 — Inventory of the original work](#step-0--inventory-of-the-original-work)
5. [Step 1 — Quality control](#step-1--quality-control)
6. [Step 2 — Association testing (SAIGE)](#step-2--association-testing-saige)
7. [Step 3 — Sensitivity analysis without relatives](#step-3--sensitivity-analysis-without-relatives)
8. [Step 4 — Corrected meta-analysis](#step-4--corrected-meta-analysis)
9. [Step 5 — FUMA input files (GRCh38 → GRCh37)](#step-5--fuma-input-files-grch38--grch37)
10. [Step 6 — FUMA SNP2GENE and MAGMA](#step-6--fuma-snp2gene-and-magma)
11. [Step 7 — FLAMES gene prioritisation](#step-7--flames-gene-prioritisation)
12. [Key results](#key-results)
13. [Software](#software)
14. [How to reproduce](#how-to-reproduce)
15. [Open items](#open-items)
16. [Data availability](#data-availability)

---

## 1. Why the analysis was rerun

Two problems were found in the previously reported analysis:

| Problem | Where found | Effect | Fix in this rerun |
|---|---|---|---|
| **Duplicate sample records** in NeuroGAP (30 pairs with KING kinship > 0.354) | During the polygenic score (PRS) work | Same people counted twice; PCs computed with duplicates present | Duplicates removed **before** variant QC and PCA (Step 1) |
| **ED6 effect scale.** ED6 was analysed in GEMMA (linear mixed model on 0/1 MDD), so its β and SE are on the risk-difference scale, not log odds | Checking the meta-analysis inputs | ED6 received ~16× too much weight in the inverse-variance meta-analysis | ED6 converted to log-OR scale before meta-analysis (Step 4) |

The previously reported genome-wide significant meta-analysis locus on chr13 (rs9531855 region)
does **not** survive the corrections (see [Key results](#key-results)).

---

## 2. Workflow at a glance

```mermaid
flowchart TD
    A[Original analysis<br/>NeuroGAP 158/1,889<br/>SAIGE + METAL] --> B[Step 0: inventory &<br/>input checks]
    B --> C[Step 1: QC rerun<br/>duplicates removed → 155/1,859<br/>13.78 M variants, PCs in unrelateds]
    C --> D[Step 2: SAIGE GWAS<br/>GRCh38, 10 PCs]
    D --> E[Step 3: sensitivity GWAS<br/>relatives removed → 1,969]
    D --> F[Step 4: corrected meta-analysis<br/>NeuroGAP + ED6 log-OR + GPC<br/>METAL STDERR / SAMPLESIZE]
    D --> G[Step 5: lift to GRCh37<br/>NeuroGAP FUMA file]
    F --> H[Step 5: lift to GRCh37<br/>meta FUMA file, ≥ 2 cohorts]
    G --> I[Step 6: FUMA SNP2GENE + MAGMA<br/>1000G AFR, lead P < 1e-5]
    H --> I
    I --> J[Step 7: FLAMES<br/>gene prioritisation]
```

All association and meta-analysis results are on **GRCh38**. Coordinates were converted to
**GRCh37** only for FUMA, whose reference data are GRCh37.

---

## 3. Repository layout

```
MDD_GWAS_Uganda/
├── README.md                         this document
├── docs/
│   ├── GWAS_rerun_record.xlsx        scripts, Slurm job IDs, outputs and key results of the rerun
│   └── FLAMES_results.xlsx           FLAMES gene prioritisation (NeuroGAP, meta-analysis, comparison)
└── scripts/
    ├── 00_inventory/
    │   ├── gwas_inventory.sh         lists the original QC / SAIGE / METAL scripts and files (read-only)
    │   └── gwas_check2.sh            details needed to rerun exactly; copies original scripts for the record
    ├── 01_qc/
    │   └── gwas_qc_rerun.sh          QC with duplicate removal, kinship, PCA in unrelated individuals
    ├── 02_saige/
    │   └── run_saige_rerun.sh        SAIGE step 1, step 2 (chr 1-22 array), merge + summary
    ├── 03_sensitivity_unrelated/
    │   └── run_saige_unrelated.sh    removes relatives (KING > 0.0884) and repeats SAIGE
    ├── 04_meta_analysis/
    │   ├── run_meta_corrected.sh     build check, effect-scale check, three METAL analyses
    │   ├── check_meta_alleles.sh     compares published NeuroGAP METAL input with SAIGE; per-cohort top loci
    │   └── check_ed6_source.sh       confirms ED6 source (GEMMA) and effect allele
    └── 05_fuma/
        ├── fuma_neurogap_rerun.sh    NeuroGAP results GRCh38 → GRCh37, FUMA format
        └── fuma_meta_corrected.sh    meta-analysis results GRCh38 → GRCh37, FUMA format
```

All scripts are written for the ilifu cluster (Slurm, account `b75-bio-psych-gen-ag`) and use
absolute ilifu paths. They **only read** existing files and write to new folders under
`GWAS/NeuroGAP4/GWAS_rerun/`; each stops if its output already exists.

---

## Step 0 — Inventory of the original work

`scripts/00_inventory/`

* `gwas_inventory.sh` located the original QC (`01_subset_and_QC.slurm`), SAIGE
  (`NeuroGAP_rerun_MAF1_10PC.sh`, `saige_step2_maf1.sh`) and METAL scripts, and the
  liftover/rsID files used for the original FUMA submission. It reads no genotype or phenotype values.
* `gwas_check2.sh` recorded the exact settings needed to rerun the analysis and copied the
  original scripts to `GWAS_rerun/original/` for the record.

---

## Step 1 — Quality control

`scripts/01_qc/gwas_qc_rerun.sh` (sbatch; job 14472369). Output: `GWAS_rerun/qc/`.

Participants were genotyped by blended genome-exome sequencing (low-coverage WGS with exome
enrichment), coordinates on GRCh38.

| # | Step | Details | Result |
|---|---|---|---|
| 1 | Uganda subset and missingness | `--keep ug_id_to_keep.txt`; `--mind 0.05 --geno 0.05` (identical to the original QC) | 2,071 samples |
| 2 | Kinship (new) | KING-robust in PLINK 2 on LD-pruned common variants (MAF ≥ 5%, missingness ≤ 2%, HWE P > 1e-6, `--indep-pairwise 50 10 0.1`) | `kin.kin0` |
| 3 | Duplicates (new) | Kinship > 0.354 = duplicate records. Concordant MDD status: keep lowest-missingness record; discordant: remove all records in the group | 30 pairs in 28 groups |
| 4 | Variant QC | On the de-duplicated sample: `--maf 0.01 --hwe 1e-6` | 13,783,415 autosomal variants |
| 5 | PCA | MAF ≥ 5% variants pruned with `--indep-pairwise 50 10 0.1`; 20 PCs computed in individuals unrelated at 2nd degree (KING < 0.0884); everyone projected onto them | PCs not distorted by families |
| 6 | Outliers | ±3 SD on PC1/PC2 removed; PCA repeated | final PC1–PC10 |
| 7 | Phenotype file | Original covariates + new PCs for the final sample | `SAIGE_pheno_covariates_dedup.txt` |

**Final sample:** 2,014 participants (**155 cases, 1,859 controls**); previously 2,047 (158 / 1,889).
Relatives remaining (KING): 30 first-degree, 28 second-degree, 23 third-degree pairs — kept in
the main analysis, addressed in Step 3. The scree plot elbows after PC2; 10 PCs were kept as in
the original analysis.

Phenotype: lifetime MDD from the MINI (DSM-5). Covariates: age, sex, recruitment site, PC1–PC10.

---

## Step 2 — Association testing (SAIGE)

`scripts/02_saige/run_saige_rerun.sh` (run with `bash`; submits three linked jobs).
Output: `GWAS_rerun/saige/`.

| Job | Slurm ID | What |
|---|---|---|
| Step 1 | 14472698 | Null logistic mixed model: dense GRM from all QC'd variants, LOCO, `tol 0.02`, `maxiter 20`, `tolPCG 1e-5`, `maxiterPCG 500`, 30 random markers for the variance ratio. Covariates `AGE, SEX, SITE, PC1–PC10` (SEX, SITE categorical) |
| Step 2 | 14473232 (array 1–22) | SPA tests (`SPAcutoff 2`), `is_fastTest`, `minMAC 5`, `minMAF 0.01`; effects are log OR for SAIGE **Allele2** |
| Merge | 14473233 | Merged results (13,728,534 variants), λGC, comparison with the published GWAS |

SAIGE estimated the genetic variance at **τ = 0** (variance ratio 1.0), so the model reduces to
logistic regression with saddlepoint approximation; relatedness is not modelled by the GRM.
SAIGE v1.5.1 ran from a Singularity container because the original conda environment no longer
worked.

Thresholds: genome-wide P < 5×10⁻⁸; suggestive P < 1×10⁻⁵. λGC = median χ² / 0.455.

---

## Step 3 — Sensitivity analysis without relatives

`scripts/03_sensitivity_unrelated/run_saige_unrelated.sh` (bash; submits linked jobs).
Output: `GWAS_rerun/saige_unrelated/`.

Because τ = 0, relatedness was handled by removing relatives: one member of each pair at 2nd
degree or closer (KING > 0.0884; 58 pairs), greedily (most relationships first; ties → remove a
control rather than a case, then higher missingness). **45 controls, 0 cases removed → 1,969
participants (155 / 1,814).**

Same covariates, PCs and settings, except `LOCO=FALSE`: SAIGE 1.5.1 segfaulted twice in the LOCO
step (`setStartEndIndex`) on this sample, and with τ = 0 the GRM — and therefore LOCO — has no
effect on the results.

---

## Step 4 — Corrected meta-analysis

`scripts/04_meta_analysis/run_meta_corrected.sh` (bash; finds or installs METAL, then submits the job).
Output: `GWAS_rerun/meta/` (`META_*_1.tbl`, `meta_report.txt`).

| Cohort | Cases / controls | Effective N | Model | Original build |
|---|---|---|---|---|
| NeuroGAP (rerun) | 155 / 1,859 | 572.3 | SAIGE, logistic (log OR) | GRCh38 |
| ED6 | 134 / 141 *(to confirm)* | 274.8 | GEMMA LMM on 0/1 MDD | GRCh37, lifted to GRCh38 |
| GPC | 227 / 753 | 697.7 | *(to confirm)* | *(to confirm)*, on GRCh38 in the METAL input |

Effective N = 4 / (1/cases + 1/controls).

**Harmonisation and checks (all printed in `meta_report.txt`):**

* **Markers:** autosomal, `CHR:POS(GRCh38):allele:allele` (alleles sorted); within-cohort duplicates dropped.
* **Effect alleles:** NeuroGAP = SAIGE Allele2; ED6 = GEMMA allele1 (confirmed against the original
  GEMMA output by `check_ed6_source.sh`, 183,556 variants matched).
* **Build check:** ED6 and GPC positions match NeuroGAP GRCh38 positions (81.4% and 35.5%) far more
  than GRCh37 positions (1.3% and 0.8%) → both on GRCh38. The job stops if a cohort is not GRCh38.
* **ED6 scale conversion:** logOR = β / (φ(1−φ)), SE likewise, φ = 134/275 (Z and P unchanged).
  Effective N implied by the SEs: **15.9×** expected before conversion, **0.99×** after
  (NeuroGAP reference: 0.92×).
* **GPC SEs** imply only 0.37× the expected effective N, so GPC is under-weighted in the
  inverse-variance analysis — hence the sample-size-weighted check.

**Analyses (METAL):**

| Label | Scheme | ED6 | Role |
|---|---|---|---|
| `STDERR` | Inverse-variance, fixed effects | log-OR (converted) | **Main corrected result** |
| `SAMPLESIZE` | Z-score, weights = effective N | — (scale-independent) | Check that does not depend on SEs |
| `STDERR_ED6linear` | Inverse-variance | not converted (as published) | Shows the effect of the correction |

Heterogeneity: Cochran's Q and I² (`ANALYZE HETEROGENEITY`). METAL `Direction` order: NeuroGAP, ED6, GPC.

---

## Step 5 — FUMA input files (GRCh38 → GRCh37)

`scripts/05_fuma/` (each run with `bash`; finds liftOver and the chain file, then submits a job).

FUMA's reference data are GRCh37, and its GRCh38 option accepts only 3- or 6-column files (no SE,
no N), so results were lifted with **UCSC liftOver** and the **hg38ToHg19** chain. Variants moved
to another chromosome/contig are dropped; alleles on inverted segments are reverse-complemented;
variants sharing a GRCh37 position and allele pair are dropped. No rsIDs are added (FUMA matches
by chromosome, position and alleles).

Output columns (tab-delimited, gzip): `CHR BP A1 A2 P BETA SE N` — `A1` is the effect allele,
`BETA` is log OR, `N` is per-variant sample size.

| File | Source | Lifted | Dropped (chr change / duplicate) | Strand-flipped | Variants | Size |
|---|---|---|---|---|---|---|
| `NeuroGAP_rerun_FUMA_GRCh37.txt.gz` | SAIGE merged results; A1 = SAIGE Allele2; N = 2,014 | 99.62% | 8,539 / 131 | 27,645 | **13,667,876** | 168 MB |
| `META_corrected_FUMA_GRCh37.txt.gz` | `META_STDERR_1.tbl`, **variants in ≥ 2 cohorts only** (16.5 M single-cohort variants excluded); A1 = METAL Allele1; N = sum of contributing cohorts (1,255–3,269) | 100.00% (64 not lifted) | 5 / 0 | 1,831 | **7,112,051** | 89 MB |

Both files were checked against the FUMA input requirements (header, integer positions,
chromosomes 1–22, no missing P, consistent delimiter, no quotes, proper gzip, < 600 MB).

---

## Step 6 — FUMA SNP2GENE and MAGMA

Submitted at <https://fuma.ctglab.nl> (SNP2GENE → New Job), one job per file.

| Setting | Value |
|---|---|
| Genome build | GRCh37 |
| Column names | Left blank (auto-detected: `CHR`, `BP`, `A1`, `A2`, `P`, `BETA`, `SE`) |
| Sample size | Column `N` |
| **Maximum lead SNP P** | **1×10⁻⁵** (see note) |
| Maximum GWAS P for candidate SNPs | 0.05 |
| r² independent significant SNPs / lead SNPs | 0.6 / 0.1 |
| Reference panel | 1000 Genomes Phase 3 **AFR** |
| Minimum MAF | 0.01 |
| Merge loci within | 250 kb |
| Positional mapping | 10 kb |
| eQTL mapping | GTEx v8, all tissues, FDR < 0.05 |
| Chromatin interaction mapping | Not used |
| Gene types | Protein coding |
| MHC region | Excluded |
| MAGMA | On; gene window 0 kb; GTEx v8 (54 tissues) |
| Keep processed input summary statistics | On (required for FLAMES) |

**Lead-SNP threshold.** No NeuroGAP variant reaches 5×10⁻⁸ (best P = 5.05×10⁻⁸), so FUMA's default
threshold defines no loci. The first NeuroGAP submission (job 782746) failed with **ERROR:005**
("no significant SNPs") for exactly this reason; a later submission (783093) failed with
**ERROR:001** (input format), traced to entries on the submission form rather than the file. The
jobs were resubmitted with the lead-SNP threshold at 1×10⁻⁵ and completed successfully. Loci are
therefore **suggestive** and are reported as such.

Job titles: `NeuroGAP_rerun_dedup_N2014_GRCh37` and `META_corrected_NG_ED6_GPC_GRCh37`.

---

## Step 7 — FLAMES gene prioritisation

FLAMES (FUMA → FLAMES → New Job) was run on each successful SNP2GENE job. FUMA confirmed that the
MAGMA files and the processed input (`input.snps`) were present in each job, so no separate upload
was needed.

| Job | FLAMES sample size | Genes prioritised |
|---|---|---|
| NeuroGAP rerun | 2,014 | 29 loci |
| Corrected meta-analysis | 3,269 | 23 loci |

Full tables: [`docs/FLAMES_results.xlsx`](docs/FLAMES_results.xlsx) (sheets `FLAMES_NeuroGAP`,
`FLAMES_meta`, `Comparison`, `Notes`).

**Interpretation.** FLAMES was developed for fine-mapped, genome-wide significant loci in large
(mostly European) GWAS. Here it was applied to suggestive loci (P < 1×10⁻⁵) with an out-of-sample
LD reference (1000G AFR), so gene calls are **exploratory and hypothesis-generating**; its
`estimated_cumulative_precision` is calibrated on European genome-wide significant loci and
overstates confidence here.

---

## Key results

### NeuroGAP GWAS (rerun, N = 2,014)

| Measure | Published | Rerun |
|---|---|---|
| Cases / controls | 158 / 1,889 | 155 / 1,859 |
| Variants tested | — | 13,728,534 |
| λGC | — | 1.020 |
| Variants P < 5×10⁻⁸ | 0 | 0 |
| Lead variant | chr18:11,867,671 | chr18:11,867,671 (GRCh38; GRCh37 11,867,670), P = **5.05×10⁻⁸**, β = −0.68 |
| Correlation with published results | — | ≈ 0.99 |

Top suggestive loci (GRCh37): chr18:11.87 Mb (lead), chr20:44.02 Mb (P 2.3×10⁻⁷),
chr20:0.94 Mb (3.8×10⁻⁷), chr6:5.79 Mb (6.4×10⁻⁷), chr1:33.64 Mb (7.2×10⁻⁷), chr8:6.10 Mb (9.3×10⁻⁷),
chr8:77.58, chr14:84.56, chr12:46.78, chr7:82.68 and chr1:164.81 Mb (≈ 1×10⁻⁶).

**Sensitivity without relatives (N = 1,969):** effect estimates r = 0.997 with the main analysis;
λGC = 1.021; lead chr18 variant P = 5.6×10⁻⁸ → results are not driven by relatedness.

### Corrected meta-analysis (NeuroGAP + ED6 + GPC)

| Analysis | λGC (all / ≥ 2 cohorts) | P < 5×10⁻⁸ | P < 1×10⁻⁶ | P < 1×10⁻⁵ |
|---|---|---|---|---|
| **STDERR (main)** | 1.015 / 0.998 | 1 | 17 | 151 |
| SAMPLESIZE | 1.021 / 1.015 | 0 | 27 | 221 |
| STDERR, ED6 not converted | 1.015 / 0.996 | 1 | 20 | 161 |

* **Previously reported chr13 locus (rs9531855 region; GRCh38 13:85,831,618)** — published
  P = 3.65×10⁻⁸ (`+++`). Corrected: STDERR P = 0.035, SAMPLESIZE P = 0.077, direction `-++`,
  I² = 92%. With ED6 left on the linear scale it reaches P = 6.4×10⁻⁶, showing that the published
  signal was driven by ED6's inflated weight. **Not genome-wide significant after correction.**
* **12:63,590,482** (GRCh38; GRCh37 63,984,262): P = 1.9×10⁻⁸ (STDERR), β = −1.38, direction `-?-`
  (NeuroGAP and GPC only) — a rare variant largely driven by GPC; interpret with caution.
* **8:6,235,778** (GRCh38; GRCh37 6,093,299): P = 5.3×10⁻⁸ (STDERR) / 5.7×10⁻⁸ (SAMPLESIZE); the
  same region as the NeuroGAP chr8:6.10 Mb signal.
* Loci consistent in all three cohorts (`+++` / `---`, P ≈ 1–4×10⁻⁶): chr20:34.46 Mb,
  chr3:124.27 Mb, chr5:7.02 Mb, chr1:103.99 Mb (GRCh38).

### FLAMES (exploratory)

* **NeuroGAP:** PCLO (an early MDD candidate gene), GRIN2A and SORCS3 (implicated in psychiatric
  GWAS), and GNAL at the lead chr18 locus.
* **Meta-analysis:** ZNF804A, CDH2 and OPCML (previously implicated in psychiatric traits);
  DPY19L2 at the chr12 locus; MCPH1 at chr8:6.1 Mb.
* **Overlap:** PTPRU prioritised in both. The chr8:6.1 Mb signal is shared, but FLAMES picks
  ANGPT2 (NeuroGAP) vs MCPH1 (meta), illustrating the instability of gene calls at suggestive loci.

---

## Software

| Step | Software |
|---|---|
| QC, LD pruning | PLINK v1.9 (ilifu module) |
| Kinship (KING-robust), PCA and projection | PLINK v2.0.0-a.7.8 (conda, `GWAS/software/plink2_env`) |
| Association testing | SAIGE v1.5.1 (Singularity container `saige_1.5.1.sif`) |
| Meta-analysis | METAL (bioconda, `GWAS/software/metal_env`) — *version to record* |
| GRCh38 → GRCh37 | UCSC liftOver, hg38ToHg19 chain |
| Data handling and summaries | Python 3 (pandas, NumPy, SciPy) |
| Functional annotation | FUMA SNP2GENE, MAGMA (within FUMA), FLAMES (within FUMA) — *versions to record* |
| HPC | ilifu, Slurm |

---

## How to reproduce

On ilifu, copy the scripts to `GWAS/NeuroGAP4/GWAS_rerun/scripts/` and run in order:

```bash
S=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/GWAS_rerun/scripts

sbatch $S/gwas_inventory.sh               # step 0 (optional, read-only)
sbatch $S/gwas_check2.sh
sbatch $S/gwas_qc_rerun.sh                # step 1  -> GWAS_rerun/qc/
bash   $S/run_saige_rerun.sh              # step 2  -> GWAS_rerun/saige/
bash   $S/run_saige_unrelated.sh          # step 3  -> GWAS_rerun/saige_unrelated/
bash   $S/run_meta_corrected.sh           # step 4  -> GWAS_rerun/meta/
sbatch $S/check_ed6_source.sh             #          (ED6 source / allele check)
bash   $S/check_meta_alleles.sh           #          (allele and top-locus check)
bash   $S/fuma_neurogap_rerun.sh          # step 5  -> GWAS_rerun/fuma/NeuroGAP_rerun_FUMA_GRCh37.txt.gz
bash   $S/fuma_meta_corrected.sh          #          -> GWAS_rerun/fuma/META_corrected_FUMA_GRCh37.txt.gz
```

Scripts marked `bash` run a short part on the login node (finding or installing software) and
then submit Slurm jobs themselves. Each step writes a plain-text report (`qc_record.txt`,
`gwas_summary.txt`, `unrelated_summary.txt`, `meta_report.txt`, `fuma_prep_report.txt`,
`fuma_meta_report.txt`). Steps 6–7 are done on the FUMA website with the settings above.

---

## Open items

- [ ] ED6 sample size: the paper states 134 / 141 (N = 275); the ED6 QC file shows 131 / 136 with
      phenotype; no GEMMA log found to settle it.
- [ ] GPC: original build, association model, and why its SEs imply only 0.37× the expected effective N.
- [ ] Number of duplicate records removed and PCA outliers (from `qc_record.txt`).
- [ ] METAL, FUMA, MAGMA and FLAMES versions; FUMA job IDs of the successful runs.
- [ ] Confirm FLAMES gene–locus matches against `GenomicRiskLoci.txt` from both FUMA jobs.
- [ ] Recruitment, ethics and data-availability statements.

---

## Data availability

Individual-level NeuroGAP-Psychosis data are available through the study's controlled-access
procedures, not from this repository. Summary statistics: *statement to add*.

## Contact

Catherine Nabbumba — GitHub [cnabbumba](https://github.com/cnabbumba)
