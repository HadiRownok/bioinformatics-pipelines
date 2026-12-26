#!/usr/bin/env bash
# =====================================================================
#  PGP_function.sh - plant-growth-promoting (PGP) genes from HUMAnN KO tables,
#                    which genus carries them, and NCBI SRA submission files
#
#  Author: Md. Al Hadi Islam
#
#  Usage (same style as HUMANN3_KO.sh):
#    conda activate functional
#    ./PGP_function.sh ./RES/                         # HUMAnN output folder, 40 threads
#    ./PGP_function.sh ./RES/ 80                      # threads as 2nd argument (40, 30, 60, 80 ...)
#    ./PGP_function.sh ./RES/ 40 --reads ./Clean_Reads   # + SRA files (md5) for these FASTQ
#
#  Options:
#    --reads DIR   FASTQ folder to submit to SRA: md5 checksums + metadata templates
#    -t N          threads (same as the 2nd argument; default 40)
#    -o DIR        output folder (default: <RES>/PGP)
#    -h            help
#
#  Input (written by HUMANN3_KO.sh, found automatically in RES/ or RES/ForR/)
#    ko_cpm_unstratified.tsv   KO abundance per sample (CPM)
#    ko_cpm_stratified.tsv     the same, split by the taxon carrying each gene
#    ko_names.tsv              KEGG KO names (optional, from the KEGG cache)
#
#  Output in RES/PGP/  (tables + any .R script beside this file also copied to RES/PGP/ForR/)
#    PGP_KO_table.tsv            every PGP gene: category, gene, KO, KEGG name, CPM, detected
#    PGP_category_summary.tsv    per category: genes listed / detected, total CPM per sample
#    PGP_genus_contribution.tsv  per category: CPM and % contributed by each genus
#    PGP_gene_by_genus.tsv       per gene: CPM carried by each genus
#    PGP_summary.txt             the results in words
#    SRA/  (with --reads)        md5sums.tsv, SRA_metadata.tsv, BioSample_MIMS.tsv, README_SRA.txt
#
#  Threads speed up the md5 step (one file per thread). The PGP tables take seconds.
# =====================================================================
set -Eeuo pipefail

log()  { echo "[$(date '+%F %T')] $*"; }
die()  { echo "[$(date '+%F %T')] ERROR: $*" >&2; exit 1; }
usage() { awk 'NR>1 && /^#/{sub(/^# ?/,""); print; next} NR>1{exit}' "$0"; exit "${1:-0}"; }
[[ $# -ge 1 ]] || usage 1

RES=""; T=40; OUT=""; READS=""; POS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        -t) T="$2"; shift 2 ;;
        -o) OUT="$2"; shift 2 ;;
        --reads) READS="$2"; shift 2 ;;
        -h|--help) usage 0 ;;
        -*) echo "Unknown option: $1"; usage 1 ;;
        *) POS+=("$1"); shift ;;
    esac
done
RES="${POS[0]:-}"; (( ${#POS[@]} >= 2 )) && T="${POS[1]}"
[[ -d "$RES" ]] || die "HUMAnN output folder not found: '$RES'"
[[ "$T" =~ ^[1-9][0-9]*$ ]] || die "threads must be a positive integer"
RES="$(realpath "$RES")"; OUT="${OUT:-$RES/PGP}"; mkdir -p "$OUT"; OUT="$(realpath "$OUT")"
exec > >(tee -a "$OUT/PGP_function.log") 2>&1
command -v python3 >/dev/null || die "python3 not found (conda activate functional)"

find1() { for p in "$@"; do [[ -s "$p" ]] && { echo "$p"; return; }; done; echo ""; }
UNS=$(find1 "$RES/merged/split/ko_cpm_unstratified.tsv" "$RES/ForR/ko_cpm_unstratified.tsv" "$RES/ko_cpm_unstratified.tsv")
STR=$(find1 "$RES/merged/split/ko_cpm_stratified.tsv"   "$RES/ForR/ko_cpm_stratified.tsv"   "$RES/ko_cpm_stratified.tsv")
NAM=$(find1 "$RES/KEGG/kegg_db/ko_names.tsv" "$RES/ForR/ko_names.tsv" "${KEGG_DB:-/nonexistent}/ko_names.tsv")
[[ -n "$UNS" ]] || die "ko_cpm_unstratified.tsv not found in $RES (merged/split/ or ForR/)"
log "===== PGP function analysis ====="
log "KO table      : $UNS"
log "Stratified    : ${STR:-not found - genus contribution skipped}"
log "KO names      : ${NAM:-not found - names from the built-in list}"
log "Threads       : $T"

# ======================= 1-2. PGP genes + genus contribution =======================
PY="$OUT/.pgp.py"
cat > "$PY" <<'PY_EOF'
import sys, os, re, csv
from collections import defaultdict
uns, strat, names_f, out = sys.argv[1:5]

# category | gene | KO | short description
# KO numbers from KEGG ORTHOLOGY; check each against the KEGG name column in PGP_KO_table.tsv
PGP = """
Nitrogen fixation|nifH|K02588|nitrogenase iron protein
Nitrogen fixation|nifD|K02586|nitrogenase molybdenum-iron protein alpha
Nitrogen fixation|nifK|K02591|nitrogenase molybdenum-iron protein beta
Nitrogen fixation|nifE|K02587|nitrogenase cofactor biosynthesis protein NifE
Nitrogen fixation|nifN|K02592|nitrogenase cofactor biosynthesis protein NifN
Nitrogen fixation|nifB|K02585|nitrogenase cofactor biosynthesis protein NifB
Nitrogen cycling|narG|K00370|nitrate reductase alpha
Nitrogen cycling|napA|K02567|periplasmic nitrate reductase
Nitrogen cycling|nirB|K00362|nitrite reductase (NADH) large subunit
Nitrogen cycling|nirD|K00363|nitrite reductase (NADH) small subunit
Nitrogen cycling|nirK|K00368|nitrite reductase (NO-forming)
Nitrogen cycling|nosZ|K00376|nitrous-oxide reductase
Nitrogen cycling|nrfA|K03385|nitrite reductase (cytochrome c-552)
Nitrogen cycling|glnA|K01915|glutamine synthetase
Nitrogen cycling|ureC|K01428|urease alpha subunit
Phosphate solubilization|pqqA|K06135|PQQ biosynthesis protein A
Phosphate solubilization|pqqB|K06136|PQQ biosynthesis protein B
Phosphate solubilization|pqqC|K06137|PQQ synthase
Phosphate solubilization|pqqD|K06138|PQQ biosynthesis protein D
Phosphate solubilization|pqqE|K06139|PQQ biosynthesis protein E
Phosphate solubilization|gcd|K00117|quinoprotein glucose dehydrogenase
Phosphate solubilization|phoA|K01077|alkaline phosphatase
Phosphate solubilization|phoD|K01113|alkaline phosphatase D
Phosphate solubilization|phoX|K07093|alkaline phosphatase PhoX
Phosphate solubilization|appA|K01093|4-phytase / acid phosphatase
Phosphate solubilization|phy|K01083|3-phytase
Phosphate solubilization|ppk|K00937|polyphosphate kinase
Phosphate solubilization|ppx|K01524|exopolyphosphatase
Phosphate solubilization|pstS|K02040|phosphate transport substrate-binding protein
Phosphate solubilization|phoR|K07636|phosphate regulon sensor histidine kinase
Siderophore|entA/dhbA|K00216|2,3-dihydro-2,3-dihydroxybenzoate dehydrogenase
Siderophore|entB/dhbB|K01252|isochorismatase
Siderophore|entC/dhbC|K02361|isochorismate synthase
Siderophore|entD|K02362|enterobactin synthetase component D
Siderophore|entE/dhbE|K02363|2,3-dihydroxybenzoate-AMP ligase
Siderophore|entF|K02364|enterobactin synthetase component F
Siderophore|dhbF|K04780|bacillibactin synthetase component F
Siderophore|feoB|K04759|ferrous iron transport protein B
IAA synthesis|ipdC|K04103|indolepyruvate decarboxylase
IAA synthesis|iaaM|K00466|tryptophan 2-monooxygenase
IAA synthesis|nit|K01501|nitrilase
IAA synthesis|trpA|K01695|tryptophan synthase alpha
IAA synthesis|trpB|K01696|tryptophan synthase beta
IAA synthesis|trpC|K01609|indole-3-glycerol phosphate synthase
IAA synthesis|trpD|K00766|anthranilate phosphoribosyltransferase
IAA synthesis|trpE|K01657|anthranilate synthase component I
IAA synthesis|trpF|K01817|phosphoribosylanthranilate isomerase
ACC deaminase|acdS|K01505|1-aminocyclopropane-1-carboxylate deaminase
Stress tolerance|katE|K03781|catalase
Stress tolerance|katG|K03782|catalase-peroxidase
Stress tolerance|sodA|K04564|superoxide dismutase, Fe-Mn family
Stress tolerance|sodC|K04565|superoxide dismutase, Cu-Zn family
Stress tolerance|otsA|K00697|trehalose 6-phosphate synthase
Stress tolerance|otsB|K01087|trehalose 6-phosphate phosphatase
Stress tolerance|treS|K05343|maltose alpha-D-glucosyltransferase (trehalose synthase)
Stress tolerance|betA|K00108|choline dehydrogenase
Stress tolerance|betB|K00130|betaine-aldehyde dehydrogenase
Stress tolerance|proA|K00147|glutamate-5-semialdehyde dehydrogenase
Stress tolerance|proB|K00931|glutamate 5-kinase
Stress tolerance|proC|K00286|pyrroline-5-carboxylate reductase
Stress tolerance|ectA|K06718|L-2,4-diaminobutyric acid acetyltransferase (ectoine)
Stress tolerance|ectB|K00836|diaminobutyrate-2-oxoglutarate transaminase (ectoine)
Stress tolerance|ectC|K06720|L-ectoine synthase
Stress tolerance|cspA|K03704|cold shock protein
Biocontrol|chiA|K01183|chitinase
Biocontrol|srfAA|K15654|surfactin synthetase A
Biocontrol|srfAB|K15655|surfactin synthetase B
Biocontrol|srfAC|K15656|surfactin synthetase C
Biocontrol|hcnA|K10814|hydrogen cyanide synthase HcnA
Biocontrol|hcnB|K10815|hydrogen cyanide synthase HcnB
Biocontrol|hcnC|K10816|hydrogen cyanide synthase HcnC
Plant growth VOCs|alsS|K01652|acetolactate synthase (acetoin pathway)
Plant growth VOCs|alsD|K01575|acetolactate decarboxylase
Plant growth VOCs|bdhA|K00004|(R,R)-butanediol dehydrogenase
"""
rows = [l.split("|") for l in PGP.strip().splitlines()]
CATS = list(dict.fromkeys(r[0] for r in rows))
KO2 = defaultdict(list)
for c, g, k, d in rows: KO2[k].append((c, g, d))

kegg = {}
if names_f and os.path.exists(names_f):
    for l in open(names_f):
        p = l.rstrip("\n").split("\t")
        if len(p) >= 2 and re.fullmatch(r"K\d{5}", p[0]): kegg[p[0]] = p[1]

def header(f):
    h = f.readline().rstrip("\n").split("\t")
    return [re.sub(r"_Abundance(-RPKs|-CPM|-RELAB)?$", "", x) for x in h[1:]]

with open(uns) as f:
    S = header(f); ab = {}
    for l in f:
        p = l.rstrip("\n").split("\t")
        if "|" in p[0]: continue
        k = p[0].split(":")[0].strip()
        if k in KO2: ab[k] = [float(x or 0) for x in p[1:]]
z = [0.0] * len(S)
fmt = lambda v: "%.4g" % v

# ---- gene table
with open(os.path.join(out, "PGP_KO_table.tsv"), "w") as o:
    o.write("\t".join(["category", "gene", "KO", "description", "KEGG_name"] + S + ["detected_in"]) + "\n")
    for c, g, k, d in rows:
        v = ab.get(k, z)
        det = ",".join(s for s, x in zip(S, v) if x > 0) or "none"
        o.write("\t".join([c, g, k, d, kegg.get(k, "")] + [fmt(x) for x in v] + [det]) + "\n")

# ---- category summary (a KO counted once per category)
cat_ko = defaultdict(list)
for c, g, k, d in rows:
    if k not in cat_ko[c]: cat_ko[c].append(k)
summ = {}
with open(os.path.join(out, "PGP_category_summary.tsv"), "w") as o:
    o.write("\t".join(["category", "genes_listed"] + ["genes_detected_" + s for s in S] + ["CPM_" + s for s in S]) + "\n")
    for c in CATS:
        ks = cat_ko[c]
        det = [sum(1 for k in ks if ab.get(k, z)[j] > 0) for j in range(len(S))]
        tot = [sum(ab.get(k, z)[j] for k in ks) for j in range(len(S))]
        summ[c] = (len(ks), det, tot)
        o.write("\t".join([c, str(len(ks))] + [str(x) for x in det] + [fmt(x) for x in tot]) + "\n")

# ---- genus contribution from the stratified table
gen = defaultdict(lambda: [0.0] * len(S))      # (category, genus)
gg = defaultdict(lambda: [0.0] * len(S))       # (category, gene, KO, genus)
have_strat = bool(strat) and os.path.exists(strat)
if have_strat:
    with open(strat) as f:
        header(f)
        for l in f:
            p = l.rstrip("\n").split("\t")
            if "|" not in p[0]: continue
            fid, taxon = p[0].split("|", 1)
            k = fid.split(":")[0].strip()
            if k not in KO2: continue
            m = re.search(r"g__([^.|]+)", taxon)
            genus = m.group(1) if m else ("unclassified" if "unclassified" in taxon else taxon)
            v = [float(x or 0) for x in p[1:]]
            seen = set()
            for c, g, d in KO2[k]:
                gg[(c, g, k, genus)] = [a + b for a, b in zip(gg[(c, g, k, genus)], v)]
                if c in seen: continue
                seen.add(c); gen[(c, genus)] = [a + b for a, b in zip(gen[(c, genus)], v)]
    with open(os.path.join(out, "PGP_genus_contribution.tsv"), "w") as o:
        o.write("\t".join(["category", "genus"] + ["CPM_" + s for s in S] + ["pct_" + s for s in S]) + "\n")
        for c in CATS:
            items = sorted([(gn, v) for (cc, gn), v in gen.items() if cc == c], key=lambda x: -sum(x[1]))
            tot = [sum(v[j] for _, v in items) for j in range(len(S))]
            for gn, v in items:
                pct = [100 * v[j] / tot[j] if tot[j] else 0 for j in range(len(S))]
                o.write("\t".join([c, gn] + [fmt(x) for x in v] + ["%.2f" % x for x in pct]) + "\n")
    with open(os.path.join(out, "PGP_gene_by_genus.tsv"), "w") as o:
        o.write("\t".join(["category", "gene", "KO", "genus"] + S) + "\n")
        for (c, g, k, gn), v in sorted(gg.items(), key=lambda x: (CATS.index(x[0][0]), x[0][1], -sum(x[1]))):
            o.write("\t".join([c, g, k, gn] + [fmt(x) for x in v]) + "\n")

# ---- summary in words
L = ["PGP function analysis", "=====================", "",
     "Samples: " + ", ".join(S), "KO table: " + uns,
     "Abundance = CPM (gene copies per million) from HUMAnN; it measures genetic potential, not activity.", ""]
for c in CATS:
    n, det, tot = summ[c]
    L.append("%s  (%d genes listed)" % (c, n))
    for j, s in enumerate(S):
        found = [g for cc, g, k, d in rows if cc == c and ab.get(k, z)[j] > 0]
        L.append("  %-6s %2d detected, %8.2f CPM: %s" % (s, det[j], tot[j], ", ".join(found) or "-"))
    if have_strat:
        for j, s in enumerate(S):
            items = sorted([(gn, v[j]) for (cc, gn), v in gen.items() if cc == c and v[j] > 0], key=lambda x: -x[1])
            t = sum(x for _, x in items)
            if t: L.append("  %-6s carried by: %s" % (s, ", ".join("%s %.0f%%" % (gn, 100 * x / t) for gn, x in items[:4])))
    L.append("")
L += ["How to read it:",
      " - 'detected' = CPM > 0 in that sample. With one sample per tissue no test is possible;",
      "   differences between tissues are observations.",
      " - 'unclassified' genus = genes found by translated search, not linked to a species.",
      " - Check the KEGG_name column of PGP_KO_table.tsv: it should match the gene."]
if not have_strat: L.append(" - Stratified table not found: no genus contribution.")
missing = [k for k in KO2 if kegg and k not in kegg]
if missing: L.append(" - KOs not in the KEGG cache (check them): " + ", ".join(missing))
open(os.path.join(out, "PGP_summary.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L[7:]))
PY_EOF
python3 "$PY" "$UNS" "${STR:-}" "${NAM:-}" "$OUT"
rm -f "$PY"
# ---- everything the R script needs into RES/PGP/ForR/ (copy this folder to Windows)
R_DIR="$OUT/ForR"; mkdir -p "$R_DIR"
cp -f "$OUT"/PGP_*.tsv "$OUT"/PGP_summary.txt "$R_DIR/"
SELF_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
nR=0
for r in "$SELF_DIR"/*PGP*.R "$RES"/*PGP*.R; do [[ -e "$r" ]] && cp -f "$r" "$R_DIR/" && nR=$((nR+1)) || true; done
log "ForR ready: $R_DIR (PGP tables + $nR R script(s))"
(( nR > 0 )) || log "  Put Indigo_PGP_figures.R beside PGP_function.sh to copy it into ForR automatically."

# ======================= 3. NCBI SRA submission files =======================
if [[ -n "$READS" ]]; then
    [[ -d "$READS" ]] || die "--reads folder not found: $READS"
    READS="$(realpath "$READS")"; SRA="$OUT/SRA"; mkdir -p "$SRA"
    log "SRA: md5 of FASTQ in $READS with $T threads"
    find "$READS" -maxdepth 1 -type f \( -name '*.fastq.gz' -o -name '*.fq.gz' -o -name '*.fastq' -o -name '*.fq' \) -print0 \
        | sort -z | xargs -0 -P "$T" -n 1 md5sum | sort -k2 \
        | awk 'BEGIN{OFS="\t"; print "filename","md5"} {n=split($2,a,"/"); print a[n],$1}' > "$SRA/md5sums.tsv"
    nf=$(( $(wc -l < "$SRA/md5sums.tsv") - 1 )); (( nf > 0 )) || die "no FASTQ files in $READS"
    python3 - "$SRA" <<'SRA_EOF'
import sys, re, os
sra = sys.argv[1]
files = [l.split("\t")[0] for l in open(os.path.join(sra, "md5sums.tsv")).read().splitlines()[1:]]
pairs = {}
for f in files:
    m = re.match(r"^(.+?)[._]R?([12])(_001)?[._]", f)
    if m: pairs.setdefault(m.group(1), {})[m.group(2)] = f
FILL = "FILL_IN"
with open(os.path.join(sra, "SRA_metadata.tsv"), "w") as o:
    o.write("\t".join(["sample_name", "library_ID", "title", "library_strategy", "library_source", "library_selection",
                       "library_layout", "platform", "instrument_model", "design_description", "filetype",
                       "filename", "filename2"]) + "\n")
    for s, p in sorted(pairs.items()):
        o.write("\t".join([s, s + "_lib", "Shotgun metagenome of Indigofera tinctoria endophytes: " + s,
                           "WGS", "METAGENOMIC", "RANDOM", "paired", "ILLUMINA", FILL,
                           "Shotgun metagenomic library; host and human reads removed before submission", "fastq",
                           p.get("1", ""), p.get("2", "")]) + "\n")
with open(os.path.join(sra, "BioSample_MIMS.tsv"), "w") as o:
    o.write("\t".join(["sample_name", "organism", "host", "isolation_source", "collection_date", "geo_loc_name",
                       "lat_lon", "env_broad_scale", "env_local_scale", "env_medium", "host_tissue_sampled"]) + "\n")
    for s in sorted(pairs):
        o.write("\t".join([s, "plant metagenome", "Indigofera tinctoria", FILL, FILL, "Bangladesh: " + FILL,
                           FILL, "terrestrial biome", "plant-associated habitat", FILL, FILL]) + "\n")
print("SRA files for %d samples" % len(pairs))
SRA_EOF
    cat > "$SRA/README_SRA.txt" <<EOF
NCBI SRA submission - files prepared by PGP_function.sh
FASTQ folder: $READS
Files: $nf (md5 in md5sums.tsv)

1. BioProject : https://submit.ncbi.nlm.nih.gov/subs/bioproject/  (one project for the study)
2. BioSample  : package "MIMS: metagenome/environmental, plant-associated".
                Upload BioSample_MIMS.tsv after filling every FILL_IN
                (collection date, place, lat_lon, tissue: leaves / seeds / root).
3. SRA        : https://submit.ncbi.nlm.nih.gov/subs/sra/  - upload SRA_metadata.tsv
                (fill instrument_model, e.g. Illumina NovaSeq 6000), then the FASTQ:
                  ascp or ftp to the folder NCBI gives you, or the web uploader for small files.
4. Put the BioProject accession (PRJNAxxxxxx) in the paper's Data availability statement.

Submit host-removed reads (human reads must not be uploaded). md5sums.tsv lets NCBI and
you confirm the files arrived intact.
EOF
    log "SRA files ready: $SRA (fill FILL_IN fields before upload)"
fi

log "===== Done. Results in $OUT ====="
log "  PGP_summary.txt  - read this first"
log "  PGP_KO_table.tsv, PGP_category_summary.tsv, PGP_genus_contribution.tsv, PGP_gene_by_genus.tsv"
log "NEXT: copy $R_DIR to the laptop, open Indigo_PGP_figures.R, set DATA_DIR to that folder and run it."
