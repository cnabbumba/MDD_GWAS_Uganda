#!/bin/bash
#SBATCH --job-name=gwas_chk2
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/logs/gwas_check2_%j.out
# Details needed to rerun the GWAS exactly. READ-ONLY (copies the original scripts into
# GWAS_rerun/original_scripts for the record; prints no individual values).
W=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4
R=$W/GWAS_rerun
JOB=${SLURM_JOB_ID:-manual}
OUT=$R/check_${JOB}; mkdir -p "$OUT" "$R/original_scripts"
{
echo "GWAS rerun check: $(date)"
echo; echo "===== 1. Phenotype file used by SAIGE ====="
P=$W/SAIGE_pheno_covariates.txt
ls -l "$P"; echo "columns: $(head -1 "$P")"; echo "rows (excl. header): $(($(wc -l < "$P")-1))"
awk 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} {ph[$c["PHENO"]]++; s[$c["SITE"]]++; x[$c["SEX"]]++}
     END{printf "PHENO counts:"; for(k in ph) printf " %s=%d", k, ph[k]; print "";
         printf "SITE counts:"; for(k in s) printf " %s=%d", k, s[k]; print "";
         printf "SEX counts:"; for(k in x) printf " %s=%d", k, x[k]; print ""}' "$P"
echo; echo "===== 2. Genotype file used by SAIGE ====="
ls -l $W/neurogap_uganda_qc2_maf1.{bed,bim,fam}
echo "variants: $(wc -l < $W/neurogap_uganda_qc2_maf1.bim); samples: $(wc -l < $W/neurogap_uganda_qc2_maf1.fam)"
echo "first bim line: $(head -1 $W/neurogap_uganda_qc2_maf1.bim)"
echo; echo "===== 3. SAIGE version in the original environment (saige_env2) ====="
E=/users/nabbumbacatherine/.conda/envs/saige_env2
ls -d $E 2>/dev/null && ls $E/conda-meta 2>/dev/null | grep -i saige
$E/bin/Rscript -e 'cat("SAIGE", as.character(packageVersion("SAIGE")), "\n")' 2>&1 | tail -1
echo; echo "===== 4. Step 1 and step 2 outputs of the published run ====="
ls -l $W/SAIGE_step1_MDD_maf1_10pc.rda $W/SAIGE_step1_MDD_maf1_10pc.varianceRatio.txt $W/SAIGE_step2_MDD_maf1_10pc.txt 2>&1
echo "step2 rows: $(($(wc -l < $W/SAIGE_step2_MDD_maf1_10pc.txt)-1))"
echo "step2 header: $(head -1 $W/SAIGE_step2_MDD_maf1_10pc.txt)"
ls -t $W/logs/rerun_maf1_*.log $W/logs/step2_maf1_*.log 2>/dev/null | head -3 | while read f; do echo "--- $f"; grep -i -m5 "samples\|N_case\|cases\|controls\|version" "$f"; done
echo; echo "===== 5. Which NeuroGAP file fed each meta-analysis ====="
for f in $W/SAIGE_metal.txt $W/SAIGE_metal_maf1.txt $W/corrected/NeuroGAP_rsid_metal.txt; do
  [ -f "$f" ] && { ls -l --time-style=+%Y-%m-%d "$f"; echo "   rows $(($(wc -l < "$f")-1)); header: $(head -1 "$f")"; }; done
echo "Scripts that write SAIGE_metal.txt:"; grep -l "SAIGE_metal.txt" $W/*.sh $W/*.slurm $W/scripts/* $W/corrected/* 2>/dev/null
echo; echo "META_MDD_corrected_1.tbl.info:"; cat $W/corrected/META_MDD_corrected_1.tbl.info 2>/dev/null
echo; echo "===== 6. ED6 and GPC meta-analysis inputs (header + 2 rows, N values) ====="
for f in $W/corrected/ED6_rsid_metal.txt $W/corrected/GPC_rsid_metal.txt; do
  echo "--- $f"; head -3 "$f"; echo "distinct N: $(awk -F'\t' 'NR>1{print $NF}' "$f" | sort -u | head -5 | tr '\n' ' ')"; done
echo; echo "===== 7. Copy of the original scripts (for the GWAS GitHub record) ====="
for f in $W/01_subset_and_QC.slurm $W/02_LD_pruning_and_PCA.slurm $W/03_prepare_sumstats_for_metal.sh \
         $W/scripts/NeuroGAP_rerun_MAF1_10PC.sh $W/scripts/saige_step2_maf1.sh $W/scripts/run_metal_maf1.sh \
         $W/corrected/*.sh $W/corrected/*.py $W/corrected/metal_corrected.txt $W/scripts/*.py $W/scripts/plot_*.sh; do
  [ -f "$f" ] && cp -p "$f" "$R/original_scripts/" && echo "copied $(basename "$f")"
done
echo; echo "Done."
} 2>&1 | tee "$OUT/check.txt"
