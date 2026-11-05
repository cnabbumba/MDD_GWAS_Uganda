#!/bin/bash
#SBATCH --job-name=gwas_inv
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/logs/gwas_inventory_%j.out
# =====================================================================
# INVENTORY OF THE ORIGINAL GWAS WORK (NeuroGAP SAIGE GWAS, METAL meta-analysis,
# liftover/rsID annotation for FUMA). READ-ONLY: lists files and prints the
# scripts; reads no genotype or phenotype values. Excludes the PRS folder.
# Output (this run only): GWAS/NeuroGAP4/gwas_inventory_<jobID>/inventory.txt
# =====================================================================
G=/ilifu/users/nabbumbacatherine/GWAS
JOB=${SLURM_JOB_ID:-manual_$(date +%Y%m%d_%H%M)}
OUT=$G/NeuroGAP4/gwas_inventory_${JOB}; mkdir -p "$OUT"
EXCL='/PRS_NeuroGAP/|/envs/|/software/|/\.git/|/conda|site-packages|/gwas_inventory_|/R/x86|/Rlib'
{
echo "GWAS inventory: $(date)   job $JOB"
echo; echo "===== 1. Top-level folders under $G (size) ====="
du -sh "$G"/* 2>/dev/null | sort -k2
echo; echo "===== 2. Script files (sh, slurm, sbatch, R, py, txt configs), newest first ====="
find "$G" \( -name "*.sh" -o -name "*.slurm" -o -name "*.sbatch" -o -name "*.R" -o -name "*.r" -o -name "*.py" -o -iname "*metal*.txt" -o -iname "*config*" \) -type f -size -2M 2>/dev/null \
  | grep -Ev "$EXCL" | xargs -r ls -lt --time-style=+%Y-%m-%d 2>/dev/null | awk '{print $6, $5, $7}' > "$OUT/script_list.txt"
cat "$OUT/script_list.txt"
echo; echo "===== 3. Which scripts run which tool (file : first matching line) ====="
for pat in createSparseGRM step1_fitNULLGLMM step2_SPAtests "saige" "metal" "METAL" "liftOver" "bcftools annotate" "plink" "gemma" "ANNOVAR\|table_annovar" "FUMA"; do
  echo "--- $pat"
  awk '{print $3}' "$OUT/script_list.txt" | xargs -r grep -l -- "$pat" 2>/dev/null | head -30
done
echo; echo "===== 4. Full text of the SAIGE, METAL and liftover scripts ====="
awk '{print $3}' "$OUT/script_list.txt" | xargs -r grep -l -e createSparseGRM -e step1_fitNULLGLMM -e step2_SPAtests -e "PROCESS" -e liftOver -e "bcftools annotate" 2>/dev/null | head -40 | while read f; do
  echo; echo "################ $f  ($(stat -c '%y' "$f" | cut -d. -f1))"
  head -200 "$f"
done
echo; echo "===== 5. SAIGE outputs and logs (step 1 model files, step 2 results, logs) ====="
find "$G" \( -name "*.rda" -o -name "*varianceRatio*" -o -name "*.sparseGRM*" -o -name "*SAIGE*" -o -name "*saige*" -o -iname "*step2*" -o -iname "*step1*" \) 2>/dev/null \
  | grep -Ev "$EXCL" | head -100 | xargs -r ls -ld --time-style=+%Y-%m-%d 2>/dev/null | awk '{print $6, $5, $7}'
echo; echo "===== 6. Phenotype / covariate / sample files (names only) ====="
find "$G" -maxdepth 4 \( -iname "*pheno*" -o -iname "*covar*" -o -iname "*.eigenvec" -o -iname "*keep*" -o -iname "*remove*" \) -type f 2>/dev/null \
  | grep -Ev "$EXCL" | head -60 | xargs -r ls -l --time-style=+%Y-%m-%d 2>/dev/null | awk '{print $6, $5, $7}'
echo; echo "===== 7. Header line of each phenotype/covariate file (column names only) ====="
find "$G" -maxdepth 4 \( -iname "*pheno*" -o -iname "*covar*" \) -type f -size -50M 2>/dev/null | grep -Ev "$EXCL" | head -20 | while read f; do
  echo "$f: $(head -1 "$f" | cut -c1-300)"; done
echo; echo "===== 8. Meta-analysis, FUMA input and annotation files ====="
find "$G" \( -iname "*.tbl" -o -iname "*.tbl.info" -o -iname "*fuma*" -o -iname "*metal*" -o -iname "*annovar*" -o -iname "*hg19*" -o -iname "*GRCh37*" \) 2>/dev/null \
  | grep -Ev "$EXCL" | head -80 | xargs -r ls -ld --time-style=+%Y-%m-%d 2>/dev/null | awk '{print $6, $5, $7}'
echo; echo "===== 9. Slurm logs that mention SAIGE or METAL (last lines) ====="
find "$G" -name "*.out" -size -5M 2>/dev/null | grep -Ev "$EXCL" | xargs -r grep -l -i -e saige -e "metal" 2>/dev/null | head -15 | while read f; do
  echo "--- $f"; tail -8 "$f"; done
echo; echo "Done. Results: $OUT/inventory.txt"
} 2>&1 | tee "$OUT/inventory.txt"
