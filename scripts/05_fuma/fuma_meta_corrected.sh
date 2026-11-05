#!/bin/bash
# =============================================================================
# FUMA input file: CORRECTED META-ANALYSIS (NeuroGAP rerun + ED6 [log-OR] + GPC)
# Run with:  bash /ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/GWAS_rerun/scripts/fuma_meta_corrected.sh
# (bash, not sbatch: part 1 finds liftOver and the chain file on the login node, then submits a job)
#
# Input : GWAS_rerun/meta/META_STDERR_1.tbl  (main corrected result: inverse-variance, ED6 converted;
#         markers CHR:POS:allele:allele in GRCh38; Direction order NeuroGAP, ED6, GPC)
# Genome builds: the meta-analysis is GRCh38; FUMA's reference is GRCh37 and its GRCh38 option
#         drops SE and N, so the results are lifted GRCh38 -> GRCh37 (UCSC liftOver, hg38ToHg19),
#         exactly as for the NeuroGAP-only FUMA file. Same checks: lift-over rate, chromosome
#         changes (dropped), inverted segments (alleles complemented), duplicated positions (dropped).
# Variants: only variants present in at least 2 of the 3 cohorts are kept (variants seen in one
#         cohort are not meta-analysed results). N per variant = total N of the cohorts that
#         contributed (NeuroGAP 2014, ED6 275, GPC 980).
# Output: GWAS_rerun/fuma/META_corrected_FUMA_GRCh37.txt.gz  (CHR BP A1 A2 P BETA SE N;
#         A1 = effect allele = METAL Allele1) and fuma_meta_report.txt
# Summary statistics only; nothing existing is modified.
# =============================================================================
set -e
G=/ilifu/users/nabbumbacatherine/GWAS
W=$G/NeuroGAP4
R=$W/GWAS_rerun
F=$R/fuma
SW=$G/software/liftover
IN=$R/meta/META_STDERR_1.tbl
OUT=$F/META_corrected_FUMA_GRCh37.txt.gz
mkdir -p $F/logs
[ -f $IN ] || { echo "Missing $IN (run the corrected meta-analysis first)"; exit 1; }
[ -f $OUT ] && { echo "$OUT already exists - stopping (move it first to rerun)."; exit 1; }

# ---- liftOver and chain (same search as the NeuroGAP FUMA script) ----------------------------
LO=$(command -v liftOver 2>/dev/null || true)
[ -z "$LO" ] && [ -x $SW/env/bin/liftOver ] && LO=$SW/env/bin/liftOver
[ -z "$LO" ] && [ -x $G/reference/liftOver ] && LO=$G/reference/liftOver
[ -z "$LO" ] && LO=$(timeout 300 find /users/nabbumbacatherine /ilifu/users/nabbumbacatherine -maxdepth 7 -name liftOver -type f -perm -u+x 2>/dev/null | head -1 || true)
[ -z "$LO" ] && { echo "liftOver not found - run fuma_neurogap_rerun.sh's install step first"; exit 1; }
CH=$(ls $SW/hg38ToHg19.over.chain.gz 2>/dev/null || true)
[ -z "$CH" ] && CH=$(timeout 300 find /ilifu/users/nabbumbacatherine /users/nabbumbacatherine -maxdepth 7 -name "hg38ToHg19.over.chain*" -type f -size +100k 2>/dev/null | head -1 || true)
[ -z "$CH" ] && { echo "hg38ToHg19 chain file not found"; exit 1; }
printf "chr18\t11867670\t11867671\ttest\t0\t+\n" > $F/lo_test.bed
$LO $F/lo_test.bed $CH $F/lo_test.out $F/lo_test.unmapped >/dev/null 2>&1 || { echo "liftOver test failed ($LO, $CH)"; exit 1; }
echo "liftOver: $LO"; echo "chain:    $CH"; rm -f $F/lo_test.*

cat > $F/fuma_meta.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=fuma_meta
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=$F/logs/fuma_meta_%j.log
set -e
mkdir -p $F/meta_tmp && cd $F/meta_tmp
$G/envs/prscs_py/bin/python - "$IN" "$OUT" "$LO" "$CH" <<'PYEOF' | tee $F/fuma_meta_report.txt
import sys, os, subprocess, numpy as np, pandas as pd
inf, outf, lo, ch = sys.argv[1:5]
NTOT = np.array([2014, 275, 980])   # NeuroGAP, ED6, GPC (METAL Direction order)
print("FUMA input preparation: corrected meta-analysis (STDERR, ED6 on log-OR scale)")
print(f"input  {inf}")
d = pd.read_csv(inf, sep="\t", usecols=["MarkerName", "Allele1", "Allele2", "Effect", "StdErr", "P-value", "Direction"], dtype=str)
print(f"variants in METAL output: {len(d):,}")
x = d.MarkerName.str.split(":", expand=True)
d["CHR"] = x[0]; d["POS"] = pd.to_numeric(x[1], errors="coerce")
for c in ("Effect", "StdErr", "P-value"): d[c] = pd.to_numeric(d[c], errors="coerce")
d = d[d.CHR.isin([str(i) for i in range(1, 23)]) & d.POS.notna() & d["P-value"].notna() & d.Effect.notna() & (d.StdErr > 0)].reset_index(drop=True)
pres = np.stack([(d.Direction.str[i] != "?").values for i in range(3)], axis=1)
d["ncoh"] = pres.sum(1); d["N"] = (pres * NTOT).sum(1)
print(f"autosomal with P, Effect, SE: {len(d):,}")
for k in (1, 2, 3): print(f"  present in {k} cohort(s): {(d.ncoh == k).sum():,}")
d = d[d.ncoh >= 2].reset_index(drop=True)
print(f"kept (present in >= 2 cohorts): {len(d):,}")
d["POS"] = d.POS.astype(np.int64)
d["A1"] = d.Allele1.str.upper(); d["A2"] = d.Allele2.str.upper()
pd.DataFrame({"c": "chr" + d.CHR, "s": d.POS - 1, "e": d.POS, "i": d.index, "z": 0, "st": "+"}).to_csv("in38.bed", sep="\t", header=False, index=False)
subprocess.run([lo, "in38.bed", ch, "out37.bed", "unmapped.bed"], check=True)
m = pd.read_csv("out37.bed", sep="\t", header=None, names=["c37", "s", "e37", "i", "z", "st"], dtype={"c37": str})
print(f"lifted to GRCh37: {len(m):,} ({100*len(m)/len(d):.2f}%); not lifted: {len(d)-len(m):,}")
m["c37"] = m.c37.str.replace("chr", "", regex=False)
m = m.join(d, on="i")
cross = (m.c37 != m.CHR).sum(); m = m[m.c37 == m.CHR].copy()
print(f"moved to another chromosome or contig (dropped): {cross:,}")
comp = str.maketrans("ACGTacgt", "TGCAtgca"); rc = lambda a: a.translate(comp)[::-1]
flip = m.st == "-"
print(f"on inverted segments (alleles reverse-complemented): {flip.sum():,}")
m.loc[flip, "A1"] = m.loc[flip, "A1"].map(rc); m.loc[flip, "A2"] = m.loc[flip, "A2"].map(rc)
lo_a = m.A1.where(m.A1 < m.A2, m.A2); hi_a = m.A2.where(m.A1 < m.A2, m.A1)
key = m.c37 + ":" + m.e37.astype(str) + ":" + lo_a + ":" + hi_a
dup = key.duplicated(keep=False)
print(f"variants sharing a GRCh37 position and allele pair (all copies dropped): {dup.sum():,}")
m = m[~dup]
o = pd.DataFrame({"CHR": m.c37.astype(int), "BP": m.e37.astype(int), "A1": m.A1, "A2": m.A2,
                  "P": m["P-value"].map(lambda v: f"{v:.4g}"), "BETA": m.Effect.map(lambda v: f"{v:.5g}"),
                  "SE": m.StdErr.map(lambda v: f"{v:.5g}"), "N": m.N.astype(int)}).sort_values(["CHR", "BP"])
assert not o.isna().any().any(), "missing values in output"
o.to_csv(outf, sep="\t", index=False, compression="gzip")
print(f"\nFUMA file: {outf}")
print(f"  variants: {len(o):,}; size {os.path.getsize(outf)/1e6:.0f} MB (FUMA limit 600 MB)")
print(f"  N values: " + ", ".join(f"{k}: {v:,}" for k, v in o.N.value_counts().sort_index().items()))
print(f"  P < 5e-8: {(m['P-value'] < 5e-8).sum()}; P < 1e-6: {(m['P-value'] < 1e-6).sum()}; P < 1e-5: {(m['P-value'] < 1e-5).sum()}")
print("  columns: CHR BP (GRCh37) A1 (effect allele = METAL Allele1) A2 P BETA (log OR) SE N")
print("\nTop 15 variants (GRCh38 -> GRCh37):")
t = m.sort_values("P-value").head(15)
print(pd.DataFrame({"CHR": t.CHR, "POS_GRCh38": t.POS, "POS_GRCh37": t.e37, "A1": t.A1, "A2": t.A2, "BETA": t.Effect.round(4),
                    "P": t["P-value"].map(lambda v: f"{v:.3g}"), "Direction": t.Direction, "N": t.N}).to_string(index=False))
for f in ("in38.bed", "out37.bed"): os.remove(f)
PYEOF
echo "Report: $F/fuma_meta_report.txt"
EOF
J=$(sbatch --parsable $F/fuma_meta.slurm)
echo "Submitted FUMA meta preparation job $J"
echo "Progress:  squeue -u \$USER     |  When done: cat $F/fuma_meta_report.txt"
