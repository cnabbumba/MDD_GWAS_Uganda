#!/bin/bash
# =============================================================================
# NeuroGAP Uganda MDD GWAS - SAIGE RERUN on the de-duplicated QC data
# Run with:  bash /ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/GWAS_rerun/scripts/run_saige_rerun.sh
# (bash, not sbatch: it submits three linked jobs)
#   job 1  SAIGE step 1 (null GLMM)            same settings as NeuroGAP_rerun_MAF1_10PC.sh
#   job 2  SAIGE step 2, chromosomes 1-22      same settings as saige_step2_maf1.sh (array job)
#   job 3  merge + summary + comparison with the published GWAS
# Inputs : GWAS_rerun/qc/qc2_maf1_dedup.{bed,bim,fam}, GWAS_rerun/qc/SAIGE_pheno_covariates_dedup.txt
# Output : GWAS_rerun/saige/   (nothing existing is modified)
# SAIGE  : the original conda environment (saige_env2) if it still works, otherwise the
#          SAIGE 1.5.1 container; the version used is written to the log.
# =============================================================================
set -e
W=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4
R=$W/GWAS_rerun
S=$R/saige; mkdir -p $S/logs $R/scripts
if [ -f $S/SAIGE_step2_MDD_dedup_10pc.txt ]; then echo "Results already exist in $S - stopping (move them first to rerun)."; exit 1; fi
for f in $R/qc/qc2_maf1_dedup.bed $R/qc/SAIGE_pheno_covariates_dedup.txt; do [ -f $f ] || { echo "Missing $f"; exit 1; }; done

# ---- shared environment block written into each job ---------------------------------
cat > $S/saige_env.sh <<'EOF'
E=/users/nabbumbacatherine/.conda/envs/saige_env2
SIF=/ilifu/users/nabbumbacatherine/GWAS/software/saige/saige_1.5.1.sif
if [ -x $E/bin/Rscript ] && $E/bin/Rscript -e 'suppressMessages(library(SAIGE))' >/dev/null 2>&1; then
  RUN1="$E/bin/Rscript $E/bin/step1_fitNULLGLMM.R"; RUN2="$E/bin/Rscript $E/bin/step2_SPAtests.R"
  echo "SAIGE: conda environment saige_env2, version $($E/bin/Rscript -e 'cat(as.character(packageVersion("SAIGE")))')"
else
  command -v singularity >/dev/null || module load singularity 2>/dev/null || module load apptainer
  RUN1="singularity exec --bind /ilifu $SIF step1_fitNULLGLMM.R"; RUN2="singularity exec --bind /ilifu $SIF step2_SPAtests.R"
  echo "SAIGE: container saige_1.5.1.sif (saige_env2 not usable)"
fi
EOF

# ---- job 1: step 1 -------------------------------------------------------------------
cat > $S/step1.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=saige1_dedup
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#SBATCH --output=$S/logs/step1_%j.log
set -e
source $S/saige_env.sh
cd $S
\$RUN1 \\
  --plinkFile=$R/qc/qc2_maf1_dedup \\
  --phenoFile=$R/qc/SAIGE_pheno_covariates_dedup.txt \\
  --phenoCol=PHENO \\
  --covarColList=AGE,SEX,SITE,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 \\
  --qCovarColList=SEX,SITE \\
  --sampleIDColinphenoFile=IID \\
  --traitType=binary \\
  --outputPrefix=$S/SAIGE_step1_MDD_dedup_10pc \\
  --outputPrefix_varRatio=$S/SAIGE_step1_MDD_dedup_10pc.varianceRatio \\
  --nThreads=16 --LOCO=TRUE --tol=0.02 --maxiter=20 --tolPCG=1e-5 --maxiterPCG=500 \\
  --SPAcutoff=2 --numRandomMarkerforVarianceRatio=30 \\
  --useSparseGRMtoFitNULL=FALSE --IsOverwriteVarianceRatioFile=TRUE
sleep 30; ls -l $S/SAIGE_step1_MDD_dedup_10pc* || true
EOF

# ---- job 2: step 2 per chromosome (array) ------------------------------------------------
cat > $S/step2.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=saige2_dedup
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --array=1-22
#SBATCH --output=$S/logs/step2_chr%a_%A.log
set -e
source $S/saige_env.sh
CHR=\$SLURM_ARRAY_TASK_ID
\$RUN2 \\
  --bedFile=$R/qc/qc2_maf1_dedup.bed --bimFile=$R/qc/qc2_maf1_dedup.bim --famFile=$R/qc/qc2_maf1_dedup.fam \\
  --SAIGEOutputFile=$S/SAIGE_step2_MDD_dedup_chr\${CHR}.txt \\
  --GMMATmodelFile=$S/SAIGE_step1_MDD_dedup_10pc.rda \\
  --varianceRatioFile=$S/SAIGE_step1_MDD_dedup_10pc.varianceRatio.txt \\
  --chrom=\${CHR} --LOCO=TRUE --is_output_moreDetails=TRUE --is_fastTest=TRUE \\
  --minMAC=5 --minMAF=0.01 --SPAcutoff=2
echo "chr\${CHR}: \$((\$(wc -l < $S/SAIGE_step2_MDD_dedup_chr\${CHR}.txt)-1)) variants"
EOF

# ---- job 3: merge, summary, comparison --------------------------------------------------
cat > $S/merge.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=saige_merge
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=$S/logs/merge_%j.log
set -e
cd $S
head -1 SAIGE_step2_MDD_dedup_chr1.txt > SAIGE_step2_MDD_dedup_10pc.txt
for c in \$(seq 1 22); do tail -n +2 SAIGE_step2_MDD_dedup_chr\$c.txt >> SAIGE_step2_MDD_dedup_10pc.txt; done
/ilifu/users/nabbumbacatherine/GWAS/envs/prscs_py/bin/python - $S/SAIGE_step2_MDD_dedup_10pc.txt $W/SAIGE_step2_MDD_maf1_10pc.txt <<'PYEOF' | tee $S/gwas_summary.txt
import sys, numpy as np, pandas as pd
from scipy import stats
new_f, old_f = sys.argv[1:3]
use = ["CHR", "POS", "MarkerID", "Allele1", "Allele2", "AF_Allele2", "BETA", "SE", "p.value", "N_case", "N_ctrl"]
def load(f):
    d = pd.read_csv(f, sep=r"\s+", usecols=lambda c: c in use, dtype={"MarkerID": str})
    return d
n = load(new_f)
lam = lambda p: np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1)
print(f"Rerun (duplicates removed): {len(n):,} variants; N_case {n.N_case.iloc[0]}, N_ctrl {n.N_ctrl.iloc[0]}")
print(f"  lambda GC {lam(n['p.value']):.4f}; P < 5e-8: {(n['p.value'] < 5e-8).sum()}; P < 1e-6: {(n['p.value'] < 1e-6).sum()}; P < 1e-5: {(n['p.value'] < 1e-5).sum()}")
print("  Top 10 variants:"); print(n.sort_values("p.value").head(10)[["CHR", "POS", "Allele1", "Allele2", "AF_Allele2", "BETA", "SE", "p.value"]].to_string(index=False))
try:
    o = load(old_f)
    print(f"\nPublished GWAS: {len(o):,} variants; N_case {o.N_case.iloc[0]}, N_ctrl {o.N_ctrl.iloc[0]}; lambda GC {lam(o['p.value']):.4f}; P < 1e-5: {(o['p.value'] < 1e-5).sum()}")
    m = n.merge(o, on=["CHR", "POS", "Allele1", "Allele2"], suffixes=("_new", "_old"))
    print(f"Shared variants: {len(m):,}")
    print(f"  correlation of BETA {np.corrcoef(m.BETA_new, m.BETA_old)[0,1]:.4f}; of -log10 P {np.corrcoef(-np.log10(m['p.value_new']), -np.log10(m['p.value_old']))[0,1]:.4f}")
    top_old = m[m["p.value_old"] < 1e-5]
    print(f"  published variants with P < 1e-5: {len(top_old)}; still P < 1e-5 in rerun: {(top_old['p.value_new'] < 1e-5).sum()}; same direction: {(np.sign(top_old.BETA_new) == np.sign(top_old.BETA_old)).sum()}")
    print("  Published top 10 in the rerun:")
    print(m.sort_values("p.value_old").head(10)[["CHR", "POS", "BETA_old", "p.value_old", "BETA_new", "p.value_new"]].to_string(index=False))
except Exception as e:
    print(f"Comparison with the published GWAS skipped: {e}")
PYEOF
echo "Summary written to $S/gwas_summary.txt"
EOF

J1=$(sbatch --parsable $S/step1.slurm)
J2=$(sbatch --parsable --dependency=afterok:$J1 $S/step2.slurm)
J3=$(sbatch --parsable --dependency=afterok:$J2 $S/merge.slurm)
echo "Submitted: step 1 = $J1; step 2 (chr 1-22) = $J2; merge/summary = $J3"
echo "Progress:  squeue -u \$USER     |  tail $S/logs/step1_${J1}.log"
echo "When done: cat $S/gwas_summary.txt"
