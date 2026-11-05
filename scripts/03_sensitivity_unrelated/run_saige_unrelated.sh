#!/bin/bash
# =============================================================================
# NeuroGAP Uganda MDD GWAS - SENSITIVITY GWAS WITHOUT RELATIVES (2nd degree or closer)
# Run with:  bash /ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/GWAS_rerun/scripts/run_saige_unrelated.sh
# (bash, not sbatch: it selects the unrelated set, then submits three linked jobs)
#
# Why: SAIGE estimated zero genetic variance (tau = 0) in the main rerun, so relatives
# were not modelled. Here one member of each pair related at 2nd degree or closer
# (KING kinship > 0.0884) is removed and the identical SAIGE analysis is repeated.
# Who is removed: greedy - the person with most such relationships first; ties broken
# by removing a control rather than a case, then the higher genotype missingness.
# Kinship: GWAS_rerun/qc/kin.kin0 (KING-robust, LD-pruned common variants, from the QC rerun).
# PCs: the PC1-PC10 of the QC rerun (already defined in unrelated individuals) are kept.
# SAIGE settings: as run_saige_rerun.sh (GRCh38) except LOCO=FALSE: SAIGE 1.5.1 segfaulted in the LOCO
# step (setStartEndIndex) on this sample twice; with tau = 0 the GRM contributes nothing, so LOCO has no effect.
#
# Output: GWAS_rerun/saige_unrelated/  (nothing existing is modified)
#   SAIGE_pheno_covariates_unrelated.txt, unrel_remove.txt (IDs - keep on ilifu)
#   SAIGE_step2_MDD_unrel_10pc.txt (merged), unrelated_summary.txt (comparison with main rerun)
# =============================================================================
set -e
W=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4
R=$W/GWAS_rerun
Q=$R/qc
S=$R/saige_unrelated; mkdir -p $S/logs
PY=/ilifu/users/nabbumbacatherine/GWAS/envs/prscs_py/bin/python
MAIN=$R/saige/SAIGE_step2_MDD_dedup_10pc.txt
if [ -f $S/SAIGE_step2_MDD_unrel_10pc.txt ]; then echo "Results already exist in $S - stopping."; exit 1; fi
for f in $Q/qc2_maf1_dedup.bed $Q/SAIGE_pheno_covariates_dedup.txt $Q/kin.kin0 $Q/kin_set.imiss $MAIN $R/saige/saige_env.sh; do
  [ -f $f ] || { echo "Missing $f"; exit 1; }; done

# ---- select unrelated individuals --------------------------------------------------------
$PY - $Q/SAIGE_pheno_covariates_dedup.txt $Q/kin.kin0 $Q/kin_set.imiss $S <<'PYEOF' | tee $S/unrelated_selection.txt
import sys, pandas as pd
ph_f, kin_f, miss_f, S = sys.argv[1:5]
ph = pd.read_csv(ph_f, sep="\t", dtype=str)
pheno = dict(zip(ph.IID, ph.PHENO))
k = pd.read_csv(kin_f, sep=r"\s+", dtype=str); k.columns = [c.lstrip("#") for c in k.columns]
k["KINSHIP"] = k.KINSHIP.astype(float)
k = k[k.IID1.isin(pheno) & k.IID2.isin(pheno)]
deg = lambda x: "duplicate/MZ" if x > 0.354 else ("1st degree" if x > 0.177 else ("2nd degree" if x > 0.0884 else "3rd degree"))
print(f"Main rerun sample: {len(ph)} (cases {(ph.PHENO=='1').sum()}, controls {(ph.PHENO=='0').sum()})")
print("Related pairs within it (KING kinship):"); print(k.KINSHIP.map(deg).value_counts().to_string())
mi = pd.read_csv(miss_f, sep=r"\s+", dtype={"IID": str}); miss = dict(zip(mi.IID, mi.F_MISS))
pairs = [(a, b) for a, b, x in zip(k.IID1, k.IID2, k.KINSHIP) if x > 0.0884]
people = set(a for p in pairs for a in p)
print(f"\nPairs at 2nd degree or closer: {len(pairs)}, involving {len(people)} people "
      f"(cases {sum(pheno[i]=='1' for i in people)})")
removed = []
while pairs:
    cnt = {}
    for a, b in pairs: cnt[a] = cnt.get(a, 0) + 1; cnt[b] = cnt.get(b, 0) + 1
    x = sorted(cnt, key=lambda i: (-cnt[i], pheno[i] == "1", -miss.get(i, 0), i))[0]
    removed.append(x); pairs = [p for p in pairs if x not in p]
rc = sum(pheno[i] == "1" for i in removed)
print(f"Removed: {len(removed)} (cases {rc}, controls {len(removed)-rc})")
keep = ph[~ph.IID.isin(removed)]
keep.to_csv(f"{S}/SAIGE_pheno_covariates_unrelated.txt", sep="\t", index=False)
ph[ph.IID.isin(removed)][["FID", "IID"]].to_csv(f"{S}/unrel_remove.txt", sep=" ", header=False, index=False)
print(f"Unrelated sample for SAIGE: {len(keep)} (cases {(keep.PHENO=='1').sum()}, controls {(keep.PHENO=='0').sum()})")
PYEOF

# ---- job 1: step 1 -------------------------------------------------------------------------
cat > $S/step1.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=saige1_unrel
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#SBATCH --output=$S/logs/step1_%j.log
set -e
source $R/saige/saige_env.sh
cd $S
# genotype file restricted to the unrelated sample (first attempt segfaulted in the null-model fit;
# a genotype file matching the phenotype file exactly removes one possible cause)
module load plink/1.9 >/dev/null 2>&1
awk 'NR>1{print \$1, \$2}' $S/SAIGE_pheno_covariates_unrelated.txt > $S/keep_unrel.txt
[ -f $S/geno_unrel.bed ] || plink --bfile $Q/qc2_maf1_dedup --keep $S/keep_unrel.txt --make-bed --out $S/geno_unrel --threads 16 >/dev/null
echo "genotype subset: \$(wc -l < $S/geno_unrel.fam) samples, \$(wc -l < $S/geno_unrel.bim) variants"
\$RUN1 \\
  --plinkFile=$S/geno_unrel \\
  --phenoFile=$S/SAIGE_pheno_covariates_unrelated.txt \\
  --phenoCol=PHENO \\
  --covarColList=AGE,SEX,SITE,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 \\
  --qCovarColList=SEX,SITE \\
  --sampleIDColinphenoFile=IID \\
  --traitType=binary \\
  --outputPrefix=$S/SAIGE_step1_MDD_unrel_10pc \\
  --nThreads=16 --LOCO=FALSE --tol=0.02 --maxiter=20 --tolPCG=1e-5 --maxiterPCG=500 \\
  --SPAcutoff=2 --numRandomMarkerforVarianceRatio=30 \\
  --useSparseGRMtoFitNULL=FALSE --IsOverwriteVarianceRatioFile=TRUE
sleep 30; ls -l $S/SAIGE_step1_MDD_unrel_10pc* || true
EOF

# ---- job 2: step 2 per chromosome (array) ----------------------------------------------------
cat > $S/step2.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=saige2_unrel
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --array=1-22
#SBATCH --output=$S/logs/step2_chr%a_%A.log
set -e
source $R/saige/saige_env.sh
CHR=\$SLURM_ARRAY_TASK_ID
\$RUN2 \\
  --bedFile=$S/geno_unrel.bed --bimFile=$S/geno_unrel.bim --famFile=$S/geno_unrel.fam \\
  --SAIGEOutputFile=$S/SAIGE_step2_MDD_unrel_chr\${CHR}.txt \\
  --GMMATmodelFile=$S/SAIGE_step1_MDD_unrel_10pc.rda \\
  --varianceRatioFile=$S/SAIGE_step1_MDD_unrel_10pc.varianceRatio.txt \\
  --chrom=\${CHR} --LOCO=FALSE --is_output_moreDetails=TRUE --is_fastTest=TRUE \\
  --minMAC=5 --minMAF=0.01 --SPAcutoff=2
echo "chr\${CHR}: \$((\$(wc -l < $S/SAIGE_step2_MDD_unrel_chr\${CHR}.txt)-1)) variants"
EOF

# ---- job 3: merge and comparison with the main rerun --------------------------------------------
cat > $S/merge.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=saige_merge_unrel
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=$S/logs/merge_%j.log
set -e
cd $S
head -1 SAIGE_step2_MDD_unrel_chr1.txt > SAIGE_step2_MDD_unrel_10pc.txt
for c in \$(seq 1 22); do tail -n +2 SAIGE_step2_MDD_unrel_chr\$c.txt >> SAIGE_step2_MDD_unrel_10pc.txt; done
echo "tau (genetic variance) in step 1 log:"; grep -i -m3 "tau" \$(ls -t $S/logs/step1_*.log | head -1) || true
$PY - $S/SAIGE_step2_MDD_unrel_10pc.txt $MAIN <<'PYEOF' | tee $S/unrelated_summary.txt
import sys, numpy as np, pandas as pd
from scipy import stats
new_f, main_f = sys.argv[1:3]
use = ["CHR", "POS", "Allele1", "Allele2", "AF_Allele2", "BETA", "SE", "p.value", "N_case", "N_ctrl"]
load = lambda f: pd.read_csv(f, sep=r"\s+", usecols=lambda c: c in use)
lam = lambda p: np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1)
u, m = load(new_f), load(main_f)
for lab, d in (("Without relatives", u), ("Main rerun (all)", m)):
    print(f"{lab}: {len(d):,} variants; cases {d.N_case.iloc[0]}, controls {d.N_ctrl.iloc[0]}; lambda GC {lam(d['p.value']):.4f}; "
          f"P < 5e-8: {(d['p.value'] < 5e-8).sum()}; P < 1e-6: {(d['p.value'] < 1e-6).sum()}; P < 1e-5: {(d['p.value'] < 1e-5).sum()}")
x = m.merge(u, on=["CHR", "POS", "Allele1", "Allele2"], suffixes=("_all", "_unrel"))
print(f"\nShared variants: {len(x):,}; correlation of BETA {np.corrcoef(x.BETA_all, x.BETA_unrel)[0,1]:.4f}; "
      f"of -log10 P {np.corrcoef(-np.log10(x['p.value_all']), -np.log10(x['p.value_unrel']))[0,1]:.4f}")
t = x[x["p.value_all"] < 1e-5]
print(f"Main-rerun variants with P < 1e-5: {len(t)}; still P < 1e-5: {(t['p.value_unrel'] < 1e-5).sum()}; "
      f"same direction: {(np.sign(t.BETA_all) == np.sign(t.BETA_unrel)).sum()}")
print("\nTop 15 variants of the main rerun, with and without relatives (GRCh38):")
print(x.sort_values("p.value_all").head(15)[["CHR", "POS", "Allele1", "Allele2", "AF_Allele2_all", "BETA_all", "SE_all", "p.value_all",
      "BETA_unrel", "SE_unrel", "p.value_unrel"]].to_string(index=False))
print("\nTop 10 variants without relatives:")
print(u.sort_values("p.value").head(10)[["CHR", "POS", "Allele1", "Allele2", "AF_Allele2", "BETA", "SE", "p.value"]].to_string(index=False))
PYEOF
echo "Summary: $S/unrelated_summary.txt"
EOF

J1=$(sbatch --parsable $S/step1.slurm)
J2=$(sbatch --parsable --dependency=afterok:$J1 $S/step2.slurm)
J3=$(sbatch --parsable --dependency=afterok:$J2 $S/merge.slurm)
echo "Submitted: step 1 = $J1; step 2 (chr 1-22) = $J2; merge/summary = $J3"
echo "When done: cat $S/unrelated_summary.txt"
