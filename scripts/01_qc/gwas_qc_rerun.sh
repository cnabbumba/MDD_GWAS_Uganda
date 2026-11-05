#!/bin/bash
#SBATCH --job-name=gwas_qc
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/logs/gwas_qc_rerun_%j.out
# =============================================================================
# NeuroGAP Uganda MDD GWAS - QC RERUN (duplicates removed before PCA)
#
#  Step 1  Same start as the published QC (01_subset_and_QC.slurm):
#          neurogap_uganda --keep ug_id_to_keep.txt, then --mind 0.05 --geno 0.05  -> qc1
#          (the existing qc1 is reused when it has the expected size, because the
#           commands are identical; otherwise it is rebuilt here)
#  Step 2  NEW  Kinship (KING-robust, PLINK 2) on LD-pruned common variants
#  Step 3  NEW  Duplicate samples (kinship > 0.354): one record kept per group if
#               MDD status agrees (lowest missingness), all records removed if it conflicts
#  Step 4  Variant QC on the de-duplicated sample: --maf 0.01 --hwe 1e-6  -> qc2_maf1_dedup
#  Step 5  LD pruning as published (--indep-pairwise 50 10 0.1 on MAF >= 5% variants) and PCA
#          PCA_MODE=B (default): PCA in unrelated individuals (kinship < 0.0884), all
#                     individuals projected onto those PCs (relatives kept for SAIGE)
#          PCA_MODE=A: PCA in everyone (as published)
#  Step 6  Outliers +-3 SD on PC1/PC2 removed, PCA repeated -> final PC1-PC10
#  Step 7  New SAIGE phenotype file (original columns, new PCs, final samples) + QC record
#
# Does not modify any existing file. All output: GWAS_rerun/qc/
# Run: sbatch /ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/GWAS_rerun/scripts/gwas_qc_rerun.sh
# =============================================================================
set -eo pipefail
PCA_MODE=${PCA_MODE:-B}
W=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4
G=/ilifu/users/nabbumbacatherine/GWAS
Q=$W/GWAS_rerun/qc
PY=/ilifu/users/nabbumbacatherine/GWAS/envs/prscs_py/bin/python
PHENO_ORIG=$W/SAIGE_pheno_covariates.txt
T=8
mkdir -p "$Q"; cd "$Q"
exec > >(tee -a "$Q/qc_record.txt") 2>&1
module load plink/1.9 >/dev/null 2>&1
echo "QC rerun started $(date); PCA_MODE=$PCA_MODE"

# ---- PLINK 2 (for KING kinship and PCA projection) --------------------------
P2=$G/software/plink2_env/bin/plink2
if [ ! -x "$P2" ]; then
  echo "Installing PLINK 2 into $G/software/plink2_env ..."
  source /users/nabbumbacatherine/miniforge3/etc/profile.d/conda.sh
  conda create -y -q -p $G/software/plink2_env -c conda-forge -c bioconda plink2 >/dev/null
fi
echo "PLINK 2: $($P2 --version | head -1)"

# ---- Step 1: qc1 --------------------------------------------------------------
echo; echo "== Step 1: subset to Uganda (ug_id_to_keep.txt) and missingness filters =="
if [ -f $W/neurogap_uganda_qc1.bed ] && [ "$(wc -l < $W/neurogap_uganda_qc1.fam)" -eq 2071 ]; then
  QC1=$W/neurogap_uganda_qc1
  echo "Reusing $QC1 (same commands as 01_subset_and_QC.slurm)"
else
  plink --bfile $W/neurogap_uganda --keep $W/ug_id_to_keep.txt --make-bed --out subset --threads $T >/dev/null
  plink --bfile subset --mind 0.05 --geno 0.05 --make-bed --out qc1 --threads $T >/dev/null
  QC1=$Q/qc1
fi
echo "qc1: $(wc -l < $QC1.fam) samples, $(wc -l < $QC1.bim) variants"

# ---- Step 2: kinship on pruned common variants ---------------------------------
echo; echo "== Step 2: kinship (KING-robust) on LD-pruned common variants =="
plink --bfile $QC1 --autosome --maf 0.05 --geno 0.02 --hwe 1e-6 --indep-pairwise 50 10 0.1 --out kin_prune --threads $T >/dev/null
plink --bfile $QC1 --extract kin_prune.prune.in --make-bed --out kin_set --threads $T >/dev/null
echo "variants used for kinship: $(wc -l < kin_set.bim)"
$P2 --bfile kin_set --make-king-table --king-table-filter 0.0442 --out kin --threads $T >/dev/null
plink --bfile kin_set --missing --out kin_set --threads $T >/dev/null

# ---- Step 3: duplicates ----------------------------------------------------------
echo; echo "== Step 3: duplicate samples (kinship > 0.354) =="
$PY - "$PHENO_ORIG" kin.kin0 kin_set.imiss <<'PYEOF'
import sys, pandas as pd, numpy as np
ph_f, kin_f, miss_f = sys.argv[1:4]
ph = pd.read_csv(ph_f, sep=r"\s+", dtype=str)
pcol = "PHENO" if "PHENO" in ph.columns else [c for c in ph.columns if c.lower() in ("mdd","pheno","phenotype")][0]
pheno = dict(zip(ph.IID, ph[pcol]))
k = pd.read_csv(kin_f, sep=r"\s+", dtype={"IID1": str, "IID2": str, "#FID1": str, "FID2": str})
k.columns = [c.lstrip("#") for c in k.columns]
fam = {**dict(zip(k.IID1, k.FID1)), **dict(zip(k.IID2, k.FID2))}
mi = pd.read_csv(miss_f, sep=r"\s+", dtype={"IID": str}); miss = dict(zip(mi.IID, mi.F_MISS))
def deg(x):
    return "duplicate/MZ" if x > 0.354 else ("1st degree" if x > 0.177 else ("2nd degree" if x > 0.0884 else "3rd degree"))
k["class"] = k.KINSHIP.apply(deg)
print("Related pairs by degree (KING kinship):"); print(k["class"].value_counts().to_string())
d = k[k.KINSHIP > 0.354]
# groups of identical samples (connected components)
par = {}
def f(x):
    par.setdefault(x, x)
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for a, b in zip(d.IID1, d.IID2): par[f(a)] = f(b)
groups = {}
for x in list(par): groups.setdefault(f(x), []).append(x)
remove, n_conc, n_disc, n_nophe = [], 0, 0, 0
for g in groups.values():
    st = {pheno.get(i) for i in g}
    if None in st and len(st - {None}) <= 1:
        n_nophe += 1
    if len(st - {None}) > 1:
        remove += g; n_disc += 1                       # conflicting MDD status: remove all
    else:
        keep = sorted(g, key=lambda i: (pheno.get(i) is None, miss.get(i, 1)))[0]
        remove += [i for i in g if i != keep]; n_conc += 1
sizes = pd.Series([len(g) for g in groups.values()]).value_counts().sort_index()
print(f"\nDuplicate groups: {len(groups)} (sizes: " + ", ".join(f"{s} records x {n}" for s, n in sizes.items()) + ")")
print(f"  same MDD status -> one record kept: {n_conc} groups; conflicting status -> all removed: {n_disc} groups; groups with a record lacking phenotype: {n_nophe}")
r = pd.DataFrame({"FID": [fam[i] for i in remove], "IID": remove})
r.to_csv("dup_remove.txt", sep=" ", header=False, index=False)
cases = sum(pheno.get(i) == "1" for i in remove)
print(f"Records removed as duplicates: {len(remove)} (cases among them: {cases})")
PYEOF

# ---- Step 4: variant QC on the de-duplicated sample --------------------------------
echo; echo "== Step 4: MAF >= 1% and HWE P > 1e-6 on the de-duplicated sample =="
plink --bfile $QC1 --remove dup_remove.txt --maf 0.01 --hwe 1e-6 --make-bed --out qc2_maf1_dedup --threads $T >/dev/null
echo "qc2_maf1_dedup: $(wc -l < qc2_maf1_dedup.fam) samples, $(wc -l < qc2_maf1_dedup.bim) variants"

# ---- Step 5-6: LD pruning, PCA, outliers, PCA again --------------------------------
echo; echo "== Step 5: LD pruning (as published: MAF >= 5%, --indep-pairwise 50 10 0.1) and PCA (mode $PCA_MODE) =="
plink --bfile qc2_maf1_dedup --maf 0.05 --indep-pairwise 50 10 0.1 --out pca_prune --threads $T >/dev/null
plink --bfile qc2_maf1_dedup --extract pca_prune.prune.in --make-bed --out pca_set --threads $T >/dev/null
echo "variants for PCA: $(wc -l < pca_set.bim)"
run_pca () {   # $1 = keep file of individuals (all or after outlier removal), $2 = output prefix
  if [ "$PCA_MODE" = "B" ]; then
    $P2 --bfile pca_set --keep "$1" --king-cutoff 0.0884 --out $2_unrel --threads $T >/dev/null
    $P2 --bfile pca_set --keep $2_unrel.king.cutoff.in.id --freq counts --pca 20 allele-wts --out $2_ref --threads $T >/dev/null
    # column positions of ID, A1 and PC1-PC20 in the .eigenvec.allele header (differ between PLINK 2 builds)
    read IDC A1C PC1C <<< $(head -1 $2_ref.eigenvec.allele | awk '{for(i=1;i<=NF;i++){if($i=="ID")a=i; if($i=="A1")b=i; if($i=="PC1")c=i}; print a, b, c}')
    $P2 --bfile pca_set --keep "$1" --read-freq $2_ref.acount --score $2_ref.eigenvec.allele $IDC $A1C header-read no-mean-imputation variance-standardize \
        --score-col-nums ${PC1C}-$((PC1C+19)) --out $2_proj --threads $T >/dev/null
    echo "  unrelated individuals used to define PCs: $(($(wc -l < $2_unrel.king.cutoff.in.id)-1)) of $(wc -l < "$1"); all projected"
    $PY - $2_proj.sscore $2_pcs.txt <<'PYEOF'
import sys, pandas as pd
s = pd.read_csv(sys.argv[1], sep=r"\s+"); s.columns = [c.lstrip("#") for c in s.columns]
pcs = [c for c in s.columns if c.startswith("PC") and c.endswith("_AVG")]
o = s[["FID", "IID"] + pcs]; o.columns = ["FID", "IID"] + [f"PC{i}" for i in range(1, len(pcs) + 1)]
o.to_csv(sys.argv[2], sep="\t", index=False)
PYEOF
    cp $2_ref.eigenval $2.eigenval
  else
    $P2 --bfile pca_set --keep "$1" --pca 20 --out $2 --threads $T >/dev/null
    awk 'BEGIN{OFS="\t"} NR==1{$1="FID"} {print}' $2.eigenvec > $2_pcs.txt
  fi
}
awk '{print $1, $2}' pca_set.fam > all_ids.txt
run_pca all_ids.txt pca1
echo; echo "== Step 6: outliers (+-3 SD on PC1 or PC2), then PCA again =="
$PY - pca1_pcs.txt <<'PYEOF'
import sys, pandas as pd
p = pd.read_csv(sys.argv[1], sep="\t", dtype={"FID": str, "IID": str})
out = pd.Series(False, index=p.index)
for c in ("PC1", "PC2"):
    z = (p[c] - p[c].mean()) / p[c].std(); out |= z.abs() > 3
p[~out][["FID", "IID"]].to_csv("after_outliers_ids.txt", sep=" ", header=False, index=False)
p[out][["FID", "IID"]].to_csv("pca_outliers.txt", sep=" ", header=False, index=False)
print(f"Outliers removed: {int(out.sum())}; remaining: {int((~out).sum())}")
PYEOF
run_pca after_outliers_ids.txt pca2
echo "Eigenvalues PC1-PC20 (final PCA):"; tr '\n' ' ' < pca2.eigenval; echo

# ---- Step 7: SAIGE phenotype file and record --------------------------------------
echo; echo "== Step 7: new SAIGE phenotype file and summary =="
$PY - "$PHENO_ORIG" pca2_pcs.txt pca_outliers.txt dup_remove.txt <<'PYEOF'
import sys, pandas as pd
ph_f, pc_f, out_f, dup_f = sys.argv[1:5]
ph = pd.read_csv(ph_f, sep=r"\s+", dtype=str)
pc = pd.read_csv(pc_f, sep="\t", dtype={"FID": str, "IID": str})
pccols = [f"PC{i}" for i in range(1, 11)]
old = [c for c in ph.columns if c in pccols]
new = ph.drop(columns=old).merge(pc[["IID"] + pccols], on="IID", how="inner")
cols = [c for c in ph.columns if c not in old] + pccols
new = new[cols]
new.to_csv("SAIGE_pheno_covariates_dedup.txt", sep="\t", index=False)
pcol = "PHENO" if "PHENO" in ph.columns else ph.columns[2]
orig_ids, new_ids = set(ph.IID), set(new.IID)
outl = set(pd.read_csv(out_f, sep=r"\s+", header=None, dtype=str)[1]) if open(out_f).read().strip() else set()
dups = set(pd.read_csv(dup_f, sep=r"\s+", header=None, dtype=str)[1]) if open(dup_f).read().strip() else set()
print(f"Original SAIGE sample: {len(ph)} (cases {int((ph[pcol]=='1').sum())}, controls {int((ph[pcol]=='0').sum())})")
print(f"New SAIGE sample:      {len(new)} (cases {int((new[pcol]=='1').sum())}, controls {int((new[pcol]=='0').sum())})")
print(f"  in original but not new: {len(orig_ids - new_ids)}  (duplicates {len((orig_ids - new_ids) & dups)}, new PCA outliers {len((orig_ids - new_ids) & outl)})")
print(f"  in new but not original (were outliers in the published PCA): {len(new_ids - orig_ids)}")
print(f"Columns: {' '.join(new.columns)}")
PYEOF
module load R/4.4.1 >/dev/null 2>&1
Rscript -e 'p <- read.delim("pca2_pcs.txt"); ph <- read.delim("SAIGE_pheno_covariates_dedup.txt"); p$case <- p$IID %in% ph$IID[ph[[if ("PHENO" %in% names(ph)) "PHENO" else names(ph)[3]]] == 1];
  png("PCA_final.png", 7.2, 7.2, units = "in", res = 200); par(mfrow = c(2, 2), mar = c(4, 4, 1, 1));
  for (k in list(c(1,2), c(1,3), c(2,3), c(3,4))) { plot(p[[k[1]+2]], p[[k[2]+2]], col = ifelse(p$case, "#eb6834", "#8a8984"), pch = 16, cex = .5, xlab = paste0("PC", k[1]), ylab = paste0("PC", k[2])) };
  invisible(dev.off());
  ev <- scan("pca2.eigenval", quiet = TRUE); png("scree_final.png", 6, 4, units = "in", res = 200); plot(ev, type = "b", pch = 16, xlab = "PC", ylab = "Eigenvalue"); abline(v = 10.5, lty = 2, col = "red"); invisible(dev.off())' \
  && echo "Plots: PCA_final.png, scree_final.png"
echo; echo "Final files in $Q:"
echo "  qc2_maf1_dedup.{bed,bim,fam}           genotypes for SAIGE (duplicates removed; outliers are dropped through the phenotype file)"
echo "  SAIGE_pheno_covariates_dedup.txt       phenotype + covariates with new PC1-PC10"
echo "  dup_remove.txt, pca_outliers.txt       removal lists (for the record; contain IDs, keep on ilifu)"
echo "QC rerun finished $(date)"
