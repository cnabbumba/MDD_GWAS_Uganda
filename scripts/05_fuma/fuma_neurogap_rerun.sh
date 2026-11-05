#!/bin/bash
# =============================================================================
# FUMA input file: NeuroGAP Uganda MDD GWAS rerun (duplicates removed), NeuroGAP only
# Run with:  bash /ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/GWAS_rerun/scripts/fuma_neurogap_rerun.sh
# (bash, not sbatch: part 1 runs on the login node because it may need internet to
#  install liftOver / download the chain file; it then submits the conversion job)
#
# Genome builds: SAIGE results are GRCh38 (NeuroGAP WGS). FUMA's reference data are
# GRCh37, and its GRCh38 option only accepts 3- or 6-column files (no SE, no N), so the
# results are lifted GRCh38 -> GRCh37 with UCSC liftOver + hg38ToHg19 chain, as in the
# published analysis. Checks: lift-over rate, variants moved to another chromosome
# (dropped), variants on inverted segments (alleles complemented), duplicated GRCh37
# positions (dropped), and overlap with the GRCh37 FUMA file of the published GWAS.
# rsIDs are not added: FUMA matches variants to its 1000 Genomes reference by
# chromosome, position and alleles, and drops variants not in the reference anyway.
#
# Input : GWAS_rerun/saige/SAIGE_step2_MDD_dedup_10pc.txt
# Output: GWAS_rerun/fuma/NeuroGAP_rerun_FUMA_GRCh37.txt.gz  (columns CHR BP A1 A2 P BETA SE N;
#         A1 = effect allele = SAIGE Allele2) and fuma_prep_report.txt
# Aggregate statistics only; nothing existing is modified.
# =============================================================================
set -e
G=/ilifu/users/nabbumbacatherine/GWAS
W=$G/NeuroGAP4
R=$W/GWAS_rerun
F=$R/fuma
SW=$G/software/liftover
IN=$R/saige/SAIGE_step2_MDD_dedup_10pc.txt
OUT=$F/NeuroGAP_rerun_FUMA_GRCh37.txt.gz
mkdir -p $F/logs $SW $R/scripts
[ -f $IN ] || { echo "Missing $IN"; exit 1; }
[ -f $OUT ] && { echo "$OUT already exists - stopping (move it first to rerun)."; exit 1; }

# ---- liftOver binary ------------------------------------------------------------------
LO=$(command -v liftOver 2>/dev/null || true)
[ -z "$LO" ] && [ -x $SW/env/bin/liftOver ] && LO=$SW/env/bin/liftOver
[ -z "$LO" ] && LO=$(timeout 300 find /users/nabbumbacatherine /ilifu/users/nabbumbacatherine -maxdepth 7 -name liftOver -type f -perm -u+x 2>/dev/null | head -1 || true)
if [ -z "$LO" ]; then
  echo "Installing UCSC liftOver into $SW/env ..."
  source /users/nabbumbacatherine/miniforge3/etc/profile.d/conda.sh
  conda create -y -q -p $SW/env -c conda-forge -c bioconda ucsc-liftover >/dev/null
  LO=$SW/env/bin/liftOver
fi

# ---- chain file (hg38 -> hg19) -----------------------------------------------------------
CH=$(ls $SW/hg38ToHg19.over.chain.gz 2>/dev/null || true)
[ -z "$CH" ] && CH=$(timeout 300 find /ilifu/users/nabbumbacatherine /users/nabbumbacatherine -maxdepth 7 -name "hg38ToHg19.over.chain*" -type f -size +100k 2>/dev/null | head -1 || true)
if [ -z "$CH" ]; then
  echo "Downloading hg38ToHg19.over.chain.gz from UCSC ..."
  wget -q -O $SW/hg38ToHg19.over.chain.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz
  CH=$SW/hg38ToHg19.over.chain.gz
fi

# ---- test liftOver on one region -----------------------------------------------------------
printf "chr18\t11867670\t11867671\ttest\t0\t+\n" > $F/lo_test.bed
$LO $F/lo_test.bed $CH $F/lo_test.out $F/lo_test.unmapped >/dev/null 2>&1 || { echo "liftOver test failed ($LO, $CH)"; exit 1; }
echo "liftOver: $LO"; echo "chain:    $CH"
echo "test: chr18:11867671 (GRCh38) -> $(awk '{print $1":"$3" strand "$6}' $F/lo_test.out) (GRCh37)"
rm -f $F/lo_test.*

# ---- GRCh37 FUMA file of the published GWAS (for the overlap check; optional) ---------------
OLD=$(find $W -maxdepth 3 -type f -iname "*fuma*" \( -iname "*neurogap*" -o -iname "*saige*" \) ! -iname "*meta*" ! -path "*GWAS_rerun*" ! -path "*PRS*" 2>/dev/null | head -1 || true)
echo "published FUMA input for comparison: ${OLD:-none found}"

# ---- conversion job ----------------------------------------------------------------------------
cat > $F/fuma_prep.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=fuma_prep
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=$F/logs/fuma_prep_%j.log
set -e
cd $F
/ilifu/users/nabbumbacatherine/GWAS/envs/prscs_py/bin/python - "$IN" "$OUT" "$LO" "$CH" "$OLD" <<'PYEOF' | tee $F/fuma_prep_report.txt
import sys, os, subprocess, numpy as np, pandas as pd
inf, outf, lo, ch, old = sys.argv[1:6]
print("FUMA input preparation: NeuroGAP rerun (duplicates removed)")
print(f"input  {inf}")
d = pd.read_csv(inf, sep=r"\s+", usecols=["CHR","POS","Allele1","Allele2","BETA","SE","p.value","N_case","N_ctrl"],
                dtype={"CHR": str, "Allele1": str, "Allele2": str})
print(f"variants in SAIGE results: {len(d):,}")
d["CHR"] = d.CHR.str.replace("chr", "", regex=False)
d = d[d.CHR.isin([str(i) for i in range(1, 23)]) & d["p.value"].notna() & d.BETA.notna() & d.SE.notna()].reset_index(drop=True)
print(f"autosomal with P, BETA, SE: {len(d):,}")
# GRCh38 -> GRCh37
with open("in38.bed", "w") as fh:
    pd.DataFrame({"c": "chr" + d.CHR, "s": d.POS - 1, "e": d.POS, "i": d.index, "z": 0, "st": "+"}).to_csv(fh, sep="\t", header=False, index=False)
subprocess.run([lo, "in38.bed", ch, "out37.bed", "unmapped.bed"], check=True)
m = pd.read_csv("out37.bed", sep="\t", header=None, names=["c37","s","e37","i","z","st"], dtype={"c37": str})
print(f"lifted to GRCh37: {len(m):,} ({100*len(m)/len(d):.2f}%); not lifted: {len(d)-len(m):,}")
print("  (about 99.8% expected for GRCh38 input; a much lower rate would mean the input was not GRCh38)")
m["c37"] = m.c37.str.replace("chr", "", regex=False)
m = m.join(d, on="i")
cross = (m.c37 != m.CHR).sum()
print(f"moved to another chromosome or to alt/random contigs (dropped): {cross:,}")
m = m[m.c37 == m.CHR].copy()
comp = str.maketrans("ACGTacgt", "TGCAtgca")
rc = lambda a: a.translate(comp)[::-1]
flip = m.st == "-"
print(f"on inverted segments (alleles reverse-complemented): {flip.sum():,}")
m.loc[flip, "Allele1"] = m.loc[flip, "Allele1"].map(rc)
m.loc[flip, "Allele2"] = m.loc[flip, "Allele2"].map(rc)
lo_a = m.Allele1.where(m.Allele1 < m.Allele2, m.Allele2); hi_a = m.Allele2.where(m.Allele1 < m.Allele2, m.Allele1)
m["key"] = m.c37 + ":" + m.e37.astype(str) + ":" + lo_a + ":" + hi_a
dup = m.key.duplicated(keep=False)
print(f"variants sharing a GRCh37 position and allele pair (all copies dropped): {dup.sum():,}")
m = m[~dup]
o = pd.DataFrame({"CHR": m.c37.astype(int), "BP": m.e37.astype(int), "A1": m.Allele2, "A2": m.Allele1,
                  "P": m["p.value"].map(lambda x: f"{x:.4g}"), "BETA": m.BETA.map(lambda x: f"{x:.5g}"),
                  "SE": m.SE.map(lambda x: f"{x:.5g}"), "N": (m.N_case + m.N_ctrl).astype(int)}).sort_values(["CHR","BP"])
o.to_csv(outf, sep="\t", index=False, compression="gzip")
print(f"\nFUMA file: {outf}")
print(f"  variants: {len(o):,}; size {os.path.getsize(outf)/1e6:.0f} MB (FUMA limit 600 MB)")
print(f"  N range {o.N.min()}-{o.N.max()}; P < 5e-8: {(m['p.value'] < 5e-8).sum()}; P < 1e-5: {(m['p.value'] < 1e-5).sum()}")
print("  columns: CHR BP (GRCh37) A1 (effect allele = SAIGE Allele2) A2 P BETA (log OR) SE N")
print("\nTop 10 variants, GRCh38 -> GRCh37:")
t = m.sort_values("p.value").head(10)
print(pd.DataFrame({"CHR": t.CHR, "POS_GRCh38": t.POS, "POS_GRCh37": t.e37, "A1": t.Allele2, "A2": t.Allele1,
                    "BETA": t.BETA.round(4), "P": t["p.value"].map(lambda x: f"{x:.3g}")}).to_string(index=False))
# overlap with the published GRCh37 FUMA input
if old and os.path.exists(old):
    try:
        h = pd.read_csv(old, sep=r"\s+", nrows=0).columns
        cc = next(c for c in h if c.upper() in ("CHR","CHROMOSOME","CHROM"))
        bc = next(c for c in h if c.upper() in ("BP","POS","POSITION","BASE_PAIR_POSITION"))
        q = pd.read_csv(old, sep=r"\s+", usecols=[cc, bc], dtype={cc: str})
        q = q[q[cc].astype(str).str.replace("chr","",regex=False).isin([str(i) for i in range(1,23)])]
        ko = q[cc].astype(str).str.replace("chr","",regex=False).astype(np.int64)*10**9 + q[bc].astype(np.int64)
        kn = o.CHR.astype(np.int64)*10**9 + o.BP.astype(np.int64)
        print(f"\nPublished FUMA input ({old}): {len(q):,} autosomal variants")
        print(f"  rerun GRCh37 positions also present in it: {np.isin(kn.values, ko.values).mean()*100:.1f}% (high = same build and same lift-over)")
    except Exception as e:
        print(f"\nComparison with published FUMA input skipped: {e}")
for f in ("in38.bed", "out37.bed"): os.remove(f)
print(f"\nNot lifted (kept for the record): {os.path.join(os.getcwd(), 'unmapped.bed')}")
PYEOF
echo "Report: $F/fuma_prep_report.txt"
EOF
J=$(sbatch --parsable $F/fuma_prep.slurm)
echo "Submitted FUMA preparation job $J"
echo "Progress:  squeue -u \$USER     |  When done: cat $F/fuma_prep_report.txt"
