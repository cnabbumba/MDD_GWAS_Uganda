#!/bin/bash
#SBATCH --job-name=ed6_chk
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/logs/ed6_check_%j.out
# Where ED6_metal.txt came from and whether its effect allele is right (GEMMA beta is for allele1).
# Summary statistics only; read-only. Report: GWAS/NeuroGAP4/logs/ed6_check_<job>.out
W=/ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4
echo "== DATADIR and the ED6 sections of the scripts"
grep -n "DATADIR=" $W/03_prepare_sumstats_for_metal.sh
sed -n '89,95p;155,195p' $W/03_prepare_sumstats_for_metal.sh
echo "--- NeuroGAP_MDD_corrected_pipeline.sh"; sed -n '225,245p' $W/NeuroGAP_MDD_corrected_pipeline.sh
echo; echo "== NOV_OCT_24 files"
find /ilifu/users/nabbumbacatherine -name "NOV_OCT_24*" -printf "%TY-%Tm-%Td  %12s  %p\n" 2>/dev/null
F=$(find /ilifu/users/nabbumbacatherine -name "NOV_OCT_24.assoc.txt" 2>/dev/null | head -1)
for L in $(find /ilifu/users/nabbumbacatherine -name "NOV_OCT_24*log*" 2>/dev/null); do echo "--- $L"; head -40 $L; done
echo; echo "== GEMMA header + 2 rows"; head -3 $F
echo; echo "== allele labels: GEMMA (allele1 = effect) vs ED6_metal.txt and raw_sumstats/ED6_metal.txt"
/ilifu/users/nabbumbacatherine/GWAS/envs/prscs_py/bin/python - "$F" $W/ED6_metal.txt $W/PRS_NeuroGAP/raw_sumstats/ED6_metal.txt $W/corrected/ED6_rsid_metal.txt <<'PYEOF'
import sys, pandas as pd, numpy as np
g = pd.read_csv(sys.argv[1], sep=r"\s+", usecols=["allele1", "allele0", "af", "beta", "se", "p_wald"], dtype={"allele1": str, "allele0": str})
print(f"GEMMA rows {len(g):,}; median se {g.se.median():.4f} (log-OR scale with N~270 would be ~0.18-0.2)")
g["k"] = g.beta.abs().round(8).astype(str) + "_" + g.se.round(8).astype(str)
g = g.drop_duplicates("k", keep=False)
for f in sys.argv[2:]:
    try:
        m = pd.read_csv(f, sep=r"\s+", usecols=["A1", "A2", "BETA", "SE"], dtype={"A1": str, "A2": str})
    except Exception as e:
        print(f"{f}: not read ({e})"); continue
    m["k"] = m.BETA.abs().round(8).astype(str) + "_" + m.SE.round(8).astype(str)
    j = m.merge(g, on="k")
    same_sign = np.sign(j.BETA) == np.sign(j.beta)
    lab_same = (j.A1.str.upper() == j.allele1.str.upper()) & (j.A2.str.upper() == j.allele0.str.upper())
    lab_swap = (j.A1.str.upper() == j.allele0.str.upper()) & (j.A2.str.upper() == j.allele1.str.upper())
    print(f"\n{f}: rows {len(m):,}; matched to GEMMA by |beta| and se: {len(j):,}")
    print(f"  A1 = GEMMA allele1, beta unchanged  (correct):            {(lab_same & same_sign).sum():,}")
    print(f"  A1 = GEMMA allele0, beta sign flipped (correct, re-coded): {(lab_swap & ~same_sign).sum():,}")
    print(f"  A1 = GEMMA allele0, beta unchanged   (WRONG: flipped):     {(lab_swap & same_sign).sum():,}")
    print(f"  A1 = GEMMA allele1, beta sign flipped (WRONG: flipped):    {(lab_same & ~same_sign).sum():,}")
    print(f"  other (strand/allele differences):                          {(~lab_same & ~lab_swap).sum():,}")
PYEOF
echo "Done."
