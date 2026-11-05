#!/bin/bash
# =============================================================================
# CORRECTED META-ANALYSIS: NeuroGAP rerun (duplicates removed) + ED6 + GPC
# Run with:  bash /ilifu/users/nabbumbacatherine/GWAS/NeuroGAP4/GWAS_rerun/scripts/run_meta_corrected.sh
# (bash, not sbatch: part 1 finds or installs METAL on the login node, then submits the job)
#
# Correction: the ED6 GWAS was run in GEMMA (linear mixed model on 0/1 MDD), so its BETA
# and SE are on the risk-difference scale, not log odds. With the inverse-variance (STDERR)
# scheme this gave ED6 about 16x too much weight. ED6 is converted to the log-OR scale with
# the standard approximation  logOR = beta / (phi(1-phi)),  SE likewise, phi = 134/275 cases
# (Z and P unchanged). Checked by the effective N implied by the SEs, before and after.
#
# Analyses (METAL, all on GRCh38, markers CHR:POS:allele:allele):
#   A  STDERR (inverse-variance), ED6 converted              <- main corrected result
#   B  SAMPLESIZE (Z-based, weights = effective N)            <- scale-independent check
#   C  STDERR with ED6 NOT converted (as published, but with the rerun NeuroGAP) <- shows the effect of the fix
# Effective N: NeuroGAP 155/1,859; ED6 134/141; GPC 227/753   (4 / (1/cases + 1/controls))
#
# Genome builds: NeuroGAP is GRCh38. The ED6 and GPC files used for the published
# meta-analysis (corrected/ED6_rsid_metal.txt, GPC_rsid_metal.txt; read via the column
# settings of corrected/metal_corrected.txt) were lifted to GRCh38. This is CHECKED: each
# cohort's positions are compared with NeuroGAP positions in GRCh38 and in GRCh37 (the
# FUMA file). The job stops if a cohort does not look like GRCh38.
#
# Output: GWAS_rerun/meta/  (inputs, METAL scripts and logs, META_*1.tbl, meta_report.txt)
# Summary statistics only; nothing existing is modified.
# =============================================================================
set -e
G=/ilifu/users/nabbumbacatherine/GWAS
W=$G/NeuroGAP4
R=$W/GWAS_rerun
M=$R/meta
CFG=$W/corrected/metal_corrected.txt
PUB=$W/corrected/META_MDD_corrected_1.tbl
NG=$R/saige/SAIGE_step2_MDD_dedup_10pc.txt
NG37=$R/fuma/NeuroGAP_rerun_FUMA_GRCh37.txt.gz
mkdir -p $M/logs
[ -f $M/META_STDERR_1.tbl ] && { echo "Results already exist in $M - stopping."; exit 1; }
for f in $CFG $NG $NG37; do [ -f $f ] || { echo "Missing $f"; exit 1; }; done
[ -f $PUB ] || PUB=$(ls $W/corrected/META*1.tbl 2>/dev/null | head -1)
echo "published meta-analysis for comparison: ${PUB:-none found}"

# ---- METAL ------------------------------------------------------------------------------------
MT=$(command -v metal 2>/dev/null || true)
[ -z "$MT" ] && [ -x $G/software/metal_env/bin/metal ] && MT=$G/software/metal_env/bin/metal
[ -z "$MT" ] && MT=$(timeout 300 find /users/nabbumbacatherine /ilifu/users/nabbumbacatherine -maxdepth 7 -type f -name metal -perm -u+x 2>/dev/null | head -1 || true)
if [ -z "$MT" ]; then
  echo "Installing METAL into $G/software/metal_env ..."
  source /users/nabbumbacatherine/miniforge3/etc/profile.d/conda.sh
  conda create -y -q -p $G/software/metal_env -c conda-forge -c bioconda metal >/dev/null
  MT=$G/software/metal_env/bin/metal
fi
echo "QUIT" | $MT 2>&1 | grep -m1 -i "version" || { echo "METAL at $MT does not run"; exit 1; }
echo "METAL: $MT"

cat > $M/meta.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=meta_corr
#SBATCH --account=b75-bio-psych-gen-ag
#SBATCH --partition=Main
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=$M/logs/meta_%j.log
set -e
cd $M
$G/envs/prscs_py/bin/python - "$CFG" "$NG" "$NG37" "$MT" "$M" "$PUB" <<'PYEOF' 2>&1 | tee $M/meta_report.txt
import sys, os, re, subprocess, numpy as np, pandas as pd
from scipy import stats
cfg_f, ng_f, ng37_f, metal, M, pub_f = sys.argv[1:7]
os.chdir(M)
COH = {"NeuroGAP": (155, 1859), "ED6": (134, 141), "GPC": (227, 753)}
neff = {c: 4 / (1 / a + 1 / b) for c, (a, b) in COH.items()}
PHI = 134 / 275; FAC = PHI * (1 - PHI)
AUT = [str(i) for i in range(1, 23)]
lam = lambda p: np.median(stats.chi2.isf(np.clip(p, 1e-300, 1), 1)) / stats.chi2.ppf(0.5, 1)
def hdr(t): print("\n" + "=" * 80 + "\n" + t + "\n" + "=" * 80, flush=True)
print("Corrected meta-analysis: NeuroGAP rerun + ED6 + GPC (GRCh38)")
print("Effective N: " + ", ".join(f"{c} {v:.1f}" for c, v in neff.items()))

# ---------------------------------------------------------------- 1. published METAL settings
hdr("1. Published METAL script (column settings are reused to read ED6 and GPC)")
print(open(cfg_f).read())
st = {"SEP": None}; files = {}
for line in open(cfg_f):
    w = line.split()
    if not w or w[0].startswith("#"): continue
    k = w[0].upper()
    if k == "MARKER": st["MARKER"] = w[1]
    elif k == "ALLELE": st["A1"], st["A2"] = w[1], w[2]
    elif k == "EFFECT": st["EFFECT"] = w[1]
    elif k == "STDERR": st["SE"] = w[1]
    elif k in ("PVALUE", "PVAL"): st["P"] = w[1]
    elif k == "SEPARATOR": st["SEP"] = {"TAB": "\t", "COMMA": ",", "WHITESPACE": None}.get(w[1].upper())
    elif k == "PROCESS":
        f = w[1] if os.path.isabs(w[1]) else os.path.join(os.path.dirname(cfg_f), w[1])
        for c in ("ED6", "GPC"):
            if c.lower() in os.path.basename(f).lower(): files[c] = (f, dict(st))
for c in ("ED6", "GPC"):
    if c not in files: sys.exit(f"Could not find the {c} file in {cfg_f}")
    print(f"{c}: {files[c][0]}  columns {files[c][1]}")

# ---------------------------------------------------------------- 2. read the three cohorts
hdr("2. Cohort files")
def col(h, name, alts=()):
    for n in (name,) + tuple(alts):
        if n is None: continue
        for c in h:
            if c == n: return c
        for c in h:
            if c.lower() == n.lower(): return c
    return None
def read_cohort(c):
    f, s = files[c]
    sep = s["SEP"] if s["SEP"] else r"\s+"
    h = list(pd.read_csv(f, sep=sep, nrows=0).columns)
    cm = {"MK": col(h, s.get("MARKER"), ("MarkerName", "SNP")), "A1": col(h, s.get("A1"), ("Allele1", "A1", "EA")),
          "A2": col(h, s.get("A2"), ("Allele2", "A2", "NEA")), "B": col(h, s.get("EFFECT"), ("BETA", "Effect")),
          "SE": col(h, s.get("SE"), ("SE", "StdErr")), "P": col(h, s.get("P"), ("P", "P-value", "PVAL")),
          "CHR": col(h, "CHR", ("CHROM", "chr", "#CHROM", "chromosome")), "BP": col(h, "BP", ("POS", "BP_hg38", "position"))}
    print(f"{c}: header {h}")
    print(f"   using {cm}")
    need = [cm[k] for k in ("A1", "A2", "B", "SE", "P")]
    if None in need: sys.exit(f"{c}: could not identify allele/effect/SE/P columns")
    d = pd.read_csv(f, sep=sep, usecols=list(dict.fromkeys(v for v in cm.values() if v)), dtype=str)
    o = pd.DataFrame({"EA": d[cm["A1"]].str.upper(), "NEA": d[cm["A2"]].str.upper(),
                      "BETA": pd.to_numeric(d[cm["B"]], errors="coerce"), "SE": pd.to_numeric(d[cm["SE"]], errors="coerce"),
                      "P": pd.to_numeric(d[cm["P"]], errors="coerce")})
    if cm["CHR"] and cm["BP"]:
        o["CHR"] = d[cm["CHR"]].str.replace("chr", "", regex=False); o["POS"] = pd.to_numeric(d[cm["BP"]], errors="coerce")
        src = "CHR/BP columns"
    else:
        x = d[cm["MK"]].str.extract(r"^(?:chr)?([0-9XYM]+)[:_](\d+)")
        o["CHR"] = x[0]; o["POS"] = pd.to_numeric(x[1], errors="coerce"); src = f"marker names ({cm['MK']})"
        if o.POS.notna().mean() < 0.5: sys.exit(f"{c}: positions could not be read from the marker names (e.g. {d[cm['MK']].iloc[0]})")
    print(f"   positions from {src}; example rows:"); print(o.head(3).to_string(index=False))
    return o
ng = pd.read_csv(ng_f, sep=r"\s+", usecols=["CHR", "POS", "Allele1", "Allele2", "AF_Allele2", "BETA", "SE", "p.value"], dtype={"CHR": str})
ng = pd.DataFrame({"CHR": ng.CHR.str.replace("chr", "", regex=False), "POS": ng.POS, "EA": ng.Allele2.str.upper(), "NEA": ng.Allele1.str.upper(),
                   "BETA": ng.BETA, "SE": ng.SE, "P": ng["p.value"], "AF": ng.AF_Allele2})
data = {"NeuroGAP": ng, "ED6": read_cohort("ED6"), "GPC": read_cohort("GPC")}
for c, d in data.items():
    n0 = len(d)
    d = d[d.CHR.isin(AUT) & d.EA.notna() & d.NEA.notna() & d.POS.notna() & d.BETA.notna() & (d.SE > 0) & d.P.notna()].copy()
    d["CHR"] = d.CHR.astype(int); d["POS"] = d.POS.astype(np.int64)
    lo = d.EA.where(d.EA < d.NEA, d.NEA); hi = d.NEA.where(d.EA < d.NEA, d.EA)
    d["MARKER"] = d.CHR.astype(str) + ":" + d.POS.astype(str) + ":" + lo + ":" + hi
    dup = d.MARKER.duplicated(keep=False)
    d = d[~dup]; data[c] = d
    print(f"{c}: rows {n0:,}; autosomal with valid BETA/SE/P {len(d)+dup.sum():,}; duplicated markers dropped {dup.sum():,}; used {len(d):,}; "
          f"lambda GC {lam(d.P.values):.3f}")

# ---------------------------------------------------------------- 3. genome build check
hdr("3. Genome build check (share of positions also present in NeuroGAP GRCh38 vs GRCh37)")
k38 = np.unique(data["NeuroGAP"].CHR.values.astype(np.int64) * 10**9 + data["NeuroGAP"].POS.values)
g37 = pd.read_csv(ng37_f, sep="\t", usecols=["CHR", "BP"])
k37 = np.unique(g37.CHR.values.astype(np.int64) * 10**9 + g37.BP.values.astype(np.int64)); del g37
for c in ("ED6", "GPC"):
    k = data[c].CHR.values.astype(np.int64) * 10**9 + data[c].POS.values
    p38, p37 = np.isin(k, k38).mean() * 100, np.isin(k, k37).mean() * 100
    verdict = "GRCh38" if p38 > 2 * p37 else ("GRCh37" if p37 > 2 * p38 else "UNCLEAR")
    print(f"{c}: in NeuroGAP GRCh38 {p38:.1f}%; in NeuroGAP GRCh37 {p37:.1f}%  ->  {verdict}")
    if verdict != "GRCh38": sys.exit(f"STOP: {c} does not look like GRCh38 - lift-over needed before the meta-analysis.")
del k38, k37

# ---------------------------------------------------------------- 4. effect scale
hdr("4. Effect scale: effective N implied by the SEs (MAF >= 5%, NeuroGAP allele frequencies)")
af = data["NeuroGAP"][["MARKER", "EA", "AF"]].rename(columns={"EA": "EA_ng", "AF": "AF_ng"})
def implied(d):
    x = d[["MARKER", "EA", "SE"]].merge(af, on="MARKER"); p = np.where(x.EA == x.EA_ng, x.AF_ng, 1 - x.AF_ng)
    ok = (p >= 0.05) & (p <= 0.95)
    return np.median(4 / (2 * p[ok] * (1 - p[ok]) * x.SE.values[ok] ** 2)), ok.sum()
for c in ("NeuroGAP", "ED6", "GPC"):
    v, n = implied(data[c])
    print(f"{c}: implied effective N {v:.0f} vs expected {neff[c]:.0f}  (ratio {v/neff[c]:.2f}; {n:,} variants)")
ed6_lin = data["ED6"].copy()
data["ED6"] = data["ED6"].assign(BETA=data["ED6"].BETA / FAC, SE=data["ED6"].SE / FAC)
v, n = implied(data["ED6"])
print(f"ED6 after conversion (BETA and SE / {FAC:.4f}): implied effective N {v:.0f} vs expected {neff['ED6']:.0f} (ratio {v/neff['ED6']:.2f})")
print("A ratio near 1 means the SEs are on the log-OR scale with the right sample size. NeuroGAP (SAIGE, log OR) is the reference.")
print("If GPC is far from 1, its SEs are not consistent with N = 980; analysis B (sample-size weighting) does not use SEs.")

# ---------------------------------------------------------------- 5. METAL
hdr("5. METAL")
def write(c, d, name):
    o = d[["MARKER", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P"]].copy(); o["NEFF"] = round(neff[c], 1)
    o.to_csv(name, sep="\t", index=False, float_format="%.6g"); return name
inp = {"NeuroGAP": write("NeuroGAP", data["NeuroGAP"], "NeuroGAP_rerun_meta_in.txt"),
       "ED6": write("ED6", data["ED6"], "ED6_logOR_meta_in.txt"), "GPC": write("GPC", data["GPC"], "GPC_meta_in.txt"),
       "ED6lin": write("ED6", ed6_lin, "ED6_linear_meta_in.txt")}
del ed6_lin
def run(tag, scheme, ed6):
    s = (f"SCHEME {scheme}\nSEPARATOR TAB\nMARKER MARKER\nALLELE EA NEA\nEFFECT BETA\nSTDERR SE\nPVALUE P\nWEIGHT NEFF\n"
         f"OUTFILE META_{tag}_ .tbl\n"
         f"PROCESS {inp['NeuroGAP']}\nPROCESS {inp[ed6]}\nPROCESS {inp['GPC']}\nANALYZE HETEROGENEITY\nQUIT\n")
    open(f"metal_{tag}.txt", "w").write(s)
    with open(f"logs/metal_{tag}.log", "w") as lg: subprocess.run([metal, f"metal_{tag}.txt"], stdout=lg, stderr=subprocess.STDOUT, check=True)
    print(f"{tag}: METAL script metal_{tag}.txt -> META_{tag}_1.tbl (order of Direction: NeuroGAP, ED6, GPC)")
run("STDERR", "STDERR", "ED6"); run("SAMPLESIZE", "SAMPLESIZE", "ED6"); run("STDERR_ED6linear", "STDERR", "ED6lin")

# ---------------------------------------------------------------- 6. results
hdr("6. Results")
pub = None
if pub_f and os.path.exists(pub_f):
  try:
    parts = [ch[ch["P-value"] < 5e-8] for ch in pd.read_csv(pub_f, sep="\t", usecols=["MarkerName", "Allele1", "Allele2", "P-value", "Direction"], chunksize=2_000_000)]
    pub = pd.concat(parts)
    x = pub.MarkerName.str.extract(r"^(?:chr)?(\d+)[:_](\d+)")
    pub["CHR"] = pd.to_numeric(x[0]); pub["POS"] = pd.to_numeric(x[1])
    print(f"Published meta-analysis ({pub_f}): variants with P < 5e-8: {len(pub)}")
    print(pub[["MarkerName", "Allele1", "Allele2", "P-value", "Direction"]].to_string(index=False))
  except Exception as e:
    print(f"Published meta-analysis not read: {e}"); pub = None
res = {}
for tag in ("STDERR", "SAMPLESIZE", "STDERR_ED6linear"):
    r = pd.read_csv(f"META_{tag}_1.tbl", sep="\t")
    x = r.MarkerName.str.split(":", expand=True)
    r["CHR"] = x[0].astype(int); r["POS"] = x[1].astype(np.int64)
    r["n_coh"] = 3 - r.Direction.str.count(r"\?")
    res[tag] = r
    m2 = r.n_coh >= 2
    print(f"\n--- {tag}: {len(r):,} variants ({m2.sum():,} in >= 2 cohorts); lambda GC all {lam(r['P-value'].values):.3f}, "
          f">= 2 cohorts {lam(r.loc[m2, 'P-value'].values):.3f}")
    print(f"    P < 5e-8: {(r['P-value'] < 5e-8).sum()} (in >= 2 cohorts: {((r['P-value'] < 5e-8) & m2).sum()}); "
          f"P < 1e-6: {(r['P-value'] < 1e-6).sum()}; P < 1e-5: {(r['P-value'] < 1e-5).sum()}")
    eff = ["Effect", "StdErr"] if "Effect" in r.columns else ["Zscore"]
    top = r.sort_values("P-value"); keep = []
    for _, q in top.iterrows():
        if any(q.CHR == k.CHR and abs(q.POS - k.POS) < 500_000 for k in keep): continue
        keep.append(q)
        if len(keep) == 12: break
    print("    Top independent loci (500 kb), GRCh38:")
    print(pd.DataFrame(keep)[["MarkerName", "Allele1", "Allele2"] + eff + ["P-value", "Direction", "HetISq", "HetPVal"]].to_string(index=False))
if pub is not None and len(pub):
    hdr("7. Published genome-wide significant variants in the corrected analyses (same position)")
    for _, q in pub.iterrows():
        print(f"\nPublished: {q.MarkerName} {q.Allele1}/{q.Allele2}  P {q['P-value']:.3g}  Direction {q.Direction}")
        for tag, r in res.items():
            h = r[(r.CHR == q.CHR) & (r.POS == q.POS)]
            for _, z in h.iterrows():
                e = f"Effect {z.Effect:.3f} SE {z.StdErr:.3f}" if "Effect" in r.columns else f"Z {z.Zscore:.2f}"
                print(f"   {tag:<17} {z.MarkerName} {z.Allele1}/{z.Allele2}  {e}  P {z['P-value']:.3g}  Direction {z.Direction}  HetI2 {z.HetISq}")
            if h.empty: print(f"   {tag:<17} not present")
    rs = pub[pub.CHR == 13]
    if len(rs):
        q = rs.sort_values("P-value").iloc[0]
        hdr(f"8. Published lead (chr13, rs9531855 region: GRCh38 {q.CHR}:{q.POS}) - per-cohort results")
        for c, d in list(data.items()):
            h = d[(d.CHR == q.CHR) & (d.POS == q.POS)]
            for _, z in h.iterrows():
                print(f"   {c:<9} EA {z.EA} NEA {z.NEA}  BETA {z.BETA:.3f} SE {z.SE:.3f}  P {z.P:.3g}" + (" (log-OR scale after conversion)" if c == "ED6" else ""))
            if h.empty: print(f"   {c:<9} not present")
print("\nDone.")
PYEOF
echo "Report: $M/meta_report.txt"
EOF
J=$(sbatch --parsable $M/meta.slurm)
echo "Submitted corrected meta-analysis job $J"
echo "When done: cat $M/meta_report.txt"
