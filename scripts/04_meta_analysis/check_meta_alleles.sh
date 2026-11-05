#!/bin/bash
#SBATCH --job-name=meta_chk
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/GWAS_rerun/meta/logs/check_alleles_%j.log
# Checks after the corrected meta-analysis (summary statistics only; read-only):
#  1. Was the NeuroGAP effect allele set correctly in the PUBLISHED meta-analysis input?
#     SAIGE's BETA is for Allele2; corrected/NeuroGAP_rsid_metal.txt is compared with the
#     published SAIGE output SAIGE_step2_MDD_maf1_10pc.txt at the same position.
#  2. Per-cohort results for the top corrected loci.
W=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4
M=$W/GWAS_rerun/meta
{
echo "== 1. Effect allele of NeuroGAP in the published METAL input =="
/ilifu/users/nabbumbacatherine/GWAS/envs/prscs_py/bin/python - $W/corrected/NeuroGAP_rsid_metal.txt $W/SAIGE_step2_MDD_maf1_10pc.txt <<'PYEOF'
import sys, numpy as np, pandas as pd
mf, sf = sys.argv[1:3]
m = pd.read_csv(mf, sep=r"\s+", usecols=["SNP", "A1", "A2", "BETA", "P"], dtype={"SNP": str})
x = m.SNP.str.extract(r"^(?:chr)?(\d+)[:_](\d+)"); m["CHR"] = pd.to_numeric(x[0]); m["POS"] = pd.to_numeric(x[1])
s = pd.read_csv(sf, sep=r"\s+", usecols=["CHR", "POS", "Allele1", "Allele2", "BETA", "p.value"], dtype={"CHR": str})
s["CHR"] = pd.to_numeric(s.CHR.str.replace("chr", "", regex=False), errors="coerce")
j = m.merge(s, on=["CHR", "POS"], suffixes=("_metal", "_saige"))
a1, a2, s1, s2 = (j[c].str.upper() for c in ("A1", "A2", "Allele1", "Allele2"))
eff2 = (a1 == s2) & (a2 == s1); eff1 = (a1 == s1) & (a2 == s2)
print(f"published METAL input rows {len(m):,}; matched to published SAIGE by position {len(j):,}")
print(f"  METAL A1 = SAIGE Allele2 (correct label): {eff2.sum():,};  METAL A1 = SAIGE Allele1: {eff1.sum():,}")
for lab, k in (("A1 = Allele2", eff2), ("A1 = Allele1", eff1)):
    if k.sum() > 100:
        r = np.corrcoef(j.BETA_metal[k], j.BETA_saige[k])[0, 1]
        print(f"  rows with {lab}: correlation of METAL BETA with SAIGE BETA {r:+.4f}")
print("  Correct coding: BETA correlation +1 when A1 = Allele2 (or -1 when A1 = Allele1).")
print("  Wrong coding (effect allele flipped): +1 when A1 = Allele1.")
t = j[(j.CHR == 13) & (j.POS == 85831618)]
print("\nchr13:85831618 (rs9531855) in both files:")
print(t[["SNP", "A1", "A2", "BETA_metal", "P", "Allele1", "Allele2", "BETA_saige", "p.value"]].to_string(index=False))
PYEOF
echo; echo "== 2. Per-cohort results for the top corrected loci (GRCh38) =="
for v in 12:63590482 12:63585727 8:6235778 18:39474321 1:67771820 1:103990584; do
  echo "--- $v"
  for f in NeuroGAP_rerun_meta_in.txt ED6_logOR_meta_in.txt GPC_meta_in.txt; do
    awk -v v="$v:" -v f="$f" 'index($1, v) == 1 {print "   " f ": " $0}' $M/$f; done
  for t in STDERR SAMPLESIZE; do
    awk -v v="$v:" -v t="$t" 'index($1, v) == 1 {print "   META_" t ": " $0}' $M/META_${t}_1.tbl; done
done
grep -m1 "^CHR\|^MARKER" $M/NeuroGAP_rerun_meta_in.txt | sed 's/^/   columns of the input files: /'
echo "   NeuroGAP rerun SAIGE rows for the same positions (all columns):"
for v in 12:63590482 12:63585727 8:6235778 18:39474321 1:67771820 1:103990584; do
  c=${v%%:*}; p=${v##*:}
  awk -v c="$c" -v p="$p" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; if(!done) print "     " $0; next} {x=$h["CHR"]; sub(/^chr/,"",x)} x==c && $h["POS"]==p {print "     " $0}' $W/GWAS_rerun/saige/SAIGE_step2_MDD_dedup_chr${c}.txt | { if [ "$v" = 12:63590482 ]; then cat; else tail -n +2; fi; }
done
} 2>&1 | tee $M/check_alleles.txt
