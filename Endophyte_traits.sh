#!/usr/bin/env bash
# =====================================================================
#  Endophyte_traits.sh - colonization, survival and biosafety genes from HUMAnN KO
#                        tables, and which genus carries them
#
#  Author: Md. Al Hadi Islam
#
#  Usage (same style as HUMANN3_KO.sh and PGP_function.sh):
#    conda activate functional
#    ./Endophyte_traits.sh ./RES/          # HUMAnN output folder, 40 threads
#    ./Endophyte_traits.sh ./RES/ 80       # threads as 2nd argument (40, 30, 60, 80 ...)
#    (run inside RES:  ./Endophyte_traits.sh ./ 40)
#
#  Options:
#    -t N    threads (same as the 2nd argument; default 40)
#    -o DIR  output folder (default: <RES>/Traits)
#    -h      help
#
#  Trait groups (KEGG KOs)
#    Colonization : plant cell-wall degrading enzymes, chemotaxis & motility,
#                   biofilm & adhesion, quorum sensing / quenching, secretion systems
#    Survival     : sporulation, heavy-metal tolerance
#    Biosafety    : antibiotic resistance genes (ARG), virulence factors
#
#  Input (written by HUMANN3_KO.sh, found automatically in RES/ or RES/ForR/)
#    ko_cpm_unstratified.tsv, ko_cpm_stratified.tsv, ko_names.tsv (KEGG cache)
#
#  Output in RES/Traits/   (tables + any *Trait*.R beside this file also in RES/Traits/ForR/)
#    TRAIT_KO_table.tsv            every gene: group, category, gene, KO, KEGG name, CPM, detected
#    TRAIT_category_summary.tsv    per category: genes listed / detected, total CPM per sample
#    TRAIT_genus_contribution.tsv  per category: CPM and % carried by each genus
#    TRAIT_gene_by_genus.tsv       per gene: CPM carried by each genus
#    TRAIT_summary.txt             the results in words
#
#  The tables take seconds; threads are kept for the same command line as the other scripts.
# =====================================================================
set -Eeuo pipefail

log()  { echo "[$(date '+%F %T')] $*"; }
die()  { echo "[$(date '+%F %T')] ERROR: $*" >&2; exit 1; }
usage() { awk 'NR>1 && /^#/{sub(/^# ?/,""); print; next} NR>1{exit}' "$0"; exit "${1:-0}"; }
[[ $# -ge 1 ]] || usage 1

RES=""; T=40; OUT=""; POS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        -t) T="$2"; shift 2 ;;
        -o) OUT="$2"; shift 2 ;;
        -h|--help) usage 0 ;;
        -*) echo "Unknown option: $1"; usage 1 ;;
        *) POS+=("$1"); shift ;;
    esac
done
RES="${POS[0]:-}"; (( ${#POS[@]} >= 2 )) && T="${POS[1]}"
[[ -d "$RES" ]] || die "HUMAnN output folder not found: '$RES'"
[[ "$T" =~ ^[1-9][0-9]*$ ]] || die "threads must be a positive integer"
RES="$(realpath "$RES")"; OUT="${OUT:-$RES/Traits}"; mkdir -p "$OUT"; OUT="$(realpath "$OUT")"
exec > >(tee -a "$OUT/Endophyte_traits.log") 2>&1
command -v python3 >/dev/null || die "python3 not found (conda activate functional)"

find1() { for p in "$@"; do [[ -s "$p" ]] && { echo "$p"; return; }; done; echo ""; }
UNS=$(find1 "$RES/merged/split/ko_cpm_unstratified.tsv" "$RES/ForR/ko_cpm_unstratified.tsv" "$RES/ko_cpm_unstratified.tsv")
STR=$(find1 "$RES/merged/split/ko_cpm_stratified.tsv"   "$RES/ForR/ko_cpm_stratified.tsv"   "$RES/ko_cpm_stratified.tsv")
NAM=$(find1 "$RES/KEGG/kegg_db/ko_names.tsv" "$RES/ForR/ko_names.tsv" "${KEGG_DB:-/nonexistent}/ko_names.tsv")
[[ -n "$UNS" ]] || die "ko_cpm_unstratified.tsv not found in $RES (merged/split/ or ForR/)"
log "===== Endophyte trait analysis ====="
log "KO table      : $UNS"
log "Stratified    : ${STR:-not found - genus contribution skipped}"
log "KO names      : ${NAM:-not found - names from the built-in list}"
log "Threads       : $T"

# ======================= trait genes + genus contribution =======================
PY="$OUT/.traits.py"
cat > "$PY" <<'PY_EOF'
import sys, os, re, csv
from collections import defaultdict
uns, strat, names_f, out = sys.argv[1:5]

# category | gene | KO | short description
# KO numbers from KEGG ORTHOLOGY; check each against the KEGG name column in TRAIT_KO_table.tsv
GENES = """
Plant cell-wall degradation|endoglucanase|K01179|endoglucanase (cellulase)
Plant cell-wall degradation|CBH|K01225|cellulose 1,4-beta-cellobiosidase
Plant cell-wall degradation|bglX|K05349|beta-glucosidase
Plant cell-wall degradation|bglB|K05350|beta-glucosidase
Plant cell-wall degradation|bgl|K01188|beta-glucosidase
Plant cell-wall degradation|xynA|K01181|endo-1,4-beta-xylanase
Plant cell-wall degradation|xynB|K01198|xylan 1,4-beta-xylosidase
Plant cell-wall degradation|abfA|K01209|alpha-L-arabinofuranosidase
Plant cell-wall degradation|pel|K01728|pectate lyase
Plant cell-wall degradation|pgl|K01184|polygalacturonase
Plant cell-wall degradation|pme|K01051|pectinesterase
Plant cell-wall degradation|gmuG|K01218|endo-1,4-beta-mannanase
Plant cell-wall degradation|manB|K01192|beta-mannosidase
Plant cell-wall degradation|bglS|K01199|glucan endo-1,3-beta-glucosidase
Plant cell-wall degradation|amyE|K01176|alpha-amylase
Plant cell-wall degradation|efeB|K07223|deferrochelatase / DyP-type peroxidase
Chemotaxis & motility|mcp|K03406|methyl-accepting chemotaxis protein
Chemotaxis & motility|cheA|K03407|chemotaxis histidine kinase CheA
Chemotaxis & motility|cheW|K03408|purine-binding chemotaxis protein CheW
Chemotaxis & motility|cheY|K03413|chemotaxis response regulator CheY
Chemotaxis & motility|cheB|K03412|chemotaxis methylesterase CheB
Chemotaxis & motility|cheR|K00575|chemotaxis methyltransferase CheR
Chemotaxis & motility|fliC|K02406|flagellin
Chemotaxis & motility|flgE|K02390|flagellar hook protein FlgE
Chemotaxis & motility|flhA|K02400|flagellar biosynthesis protein FlhA
Chemotaxis & motility|motA|K02556|flagellar motor protein MotA
Chemotaxis & motility|motB|K02557|flagellar motor protein MotB
Biofilm & adhesion|pgaA|K11935|poly-beta-1,6-N-acetyl-D-glucosamine export protein
Biofilm & adhesion|pgaC|K11936|poly-beta-1,6-N-acetyl-D-glucosamine synthase
Biofilm & adhesion|bcsA|K00694|cellulose synthase
Biofilm & adhesion|csgA|K04334|major curlin subunit
Biofilm & adhesion|fimA|K07345|major type 1 fimbrial subunit
Biofilm & adhesion|degU|K07692|two-component response regulator DegU
Quorum sensing|luxS|K07173|S-ribosylhomocysteine lyase (AI-2)
Quorum sensing|aiiA|K13075|N-acyl homoserine lactone hydrolase (quorum quenching)
Secretion systems|sctC (T3SS)|K03219|type III secretion protein SctC
Secretion systems|sctN (T3SS)|K03224|type III secretion ATPase SctN
Secretion systems|sctV (T3SS)|K03230|type III secretion protein SctV
Secretion systems|hcp (T6SS)|K11903|type VI secretion system secreted protein Hcp
Secretion systems|vgrG (T6SS)|K11904|type VI secretion system secreted protein VgrG
Secretion systems|virB4 (T4SS)|K03199|type IV secretion system protein VirB4
Secretion systems|virD4 (T4SS)|K03205|type IV secretion system protein VirD4
Secretion systems|tatA|K03116|sec-independent protein translocase TatA
Sporulation|spo0A|K07699|stage 0 sporulation protein A
Sporulation|spoIIE|K06382|stage II sporulation protein E
Sporulation|sigF/E/G|K03091|RNA polymerase sporulation-specific sigma factor
Heavy-metal tolerance|czcA|K15726|cobalt-zinc-cadmium resistance protein CzcA
Heavy-metal tolerance|copA|K17686|Cu+-exporting ATPase
Heavy-metal tolerance|zntA/cadA|K01534|Zn2+/Cd2+-exporting ATPase
Heavy-metal tolerance|arsC|K00537|arsenate reductase
Heavy-metal tolerance|arsB|K03893|arsenical pump membrane protein
Heavy-metal tolerance|chrA|K07240|chromate transporter
Heavy-metal tolerance|merA|K00520|mercuric reductase
Antibiotic resistance|penP|K17836|beta-lactamase class A
Antibiotic resistance|ampC|K01467|beta-lactamase class C
Antibiotic resistance|vanA|K15739|D-alanine--(R)-lactate ligase (vancomycin)
Antibiotic resistance|vanX|K08640|D-Ala-D-Ala dipeptidase (vancomycin)
Antibiotic resistance|vanY|K07260|D-alanyl-D-alanine carboxypeptidase (vancomycin)
Antibiotic resistance|tetA|K08151|tetracycline efflux MFS transporter
Antibiotic resistance|tetM/O|K18220|ribosomal protection protein (tetracycline)
Antibiotic resistance|erm|K00561|23S rRNA methyltransferase (macrolide)
Antibiotic resistance|aph(3')|K00897|kanamycin kinase (aminoglycoside)
Antibiotic resistance|cat|K19271|chloramphenicol O-acetyltransferase
Antibiotic resistance|fosB|K11210|metallothiol transferase FosB (fosfomycin)
Antibiotic resistance|bacA|K06153|undecaprenyl-diphosphatase (bacitracin)
Antibiotic resistance|arnA|K10011|UDP-4-amino-4-deoxy-L-arabinose formyltransferase (polymyxin)
Antibiotic resistance|arnT|K07264|4-amino-4-deoxy-L-arabinose transferase (polymyxin)
Antibiotic resistance|acrA|K03585|multidrug efflux membrane fusion protein
Antibiotic resistance|acrB|K18138|multidrug efflux pump
Antibiotic resistance|tolC|K12340|outer membrane efflux protein
Antibiotic resistance|emrB|K03446|MFS multidrug efflux EmrB
Antibiotic resistance|norM|K03327|MATE multidrug efflux
Virulence factors|plc|K01114|phospholipase C
Virulence factors|sph|K01117|sphingomyelin phosphodiesterase
Virulence factors|hlyIII|K11068|hemolysin III
Virulence factors|inhA|K09607|immune inhibitor A metalloprotease
"""
GROUP = {"Plant cell-wall degradation": "Colonization", "Chemotaxis & motility": "Colonization",
         "Biofilm & adhesion": "Colonization", "Quorum sensing": "Colonization",
         "Secretion systems": "Colonization", "Sporulation": "Survival",
         "Heavy-metal tolerance": "Survival", "Antibiotic resistance": "Biosafety",
         "Virulence factors": "Biosafety"}
rows = [l.split("|") for l in GENES.strip().splitlines()]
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
with open(os.path.join(out, "TRAIT_KO_table.tsv"), "w") as o:
    o.write("\t".join(["group", "category", "gene", "KO", "description", "KEGG_name"] + S + ["detected_in"]) + "\n")
    for c, g, k, d in rows:
        v = ab.get(k, z)
        det = ",".join(s for s, x in zip(S, v) if x > 0) or "none"
        o.write("\t".join([GROUP.get(c, ""), c, g, k, d, kegg.get(k, "")] + [fmt(x) for x in v] + [det]) + "\n")

# ---- category summary (a KO counted once per category)
cat_ko = defaultdict(list)
for c, g, k, d in rows:
    if k not in cat_ko[c]: cat_ko[c].append(k)
summ = {}
with open(os.path.join(out, "TRAIT_category_summary.tsv"), "w") as o:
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
    with open(os.path.join(out, "TRAIT_genus_contribution.tsv"), "w") as o:
        o.write("\t".join(["category", "genus"] + ["CPM_" + s for s in S] + ["pct_" + s for s in S]) + "\n")
        for c in CATS:
            items = sorted([(gn, v) for (cc, gn), v in gen.items() if cc == c], key=lambda x: -sum(x[1]))
            tot = [sum(v[j] for _, v in items) for j in range(len(S))]
            for gn, v in items:
                pct = [100 * v[j] / tot[j] if tot[j] else 0 for j in range(len(S))]
                o.write("\t".join([c, gn] + [fmt(x) for x in v] + ["%.2f" % x for x in pct]) + "\n")
    with open(os.path.join(out, "TRAIT_gene_by_genus.tsv"), "w") as o:
        o.write("\t".join(["category", "gene", "KO", "genus"] + S) + "\n")
        for (c, g, k, gn), v in sorted(gg.items(), key=lambda x: (CATS.index(x[0][0]), x[0][1], -sum(x[1]))):
            o.write("\t".join([c, g, k, gn] + [fmt(x) for x in v]) + "\n")

# ---- summary in words
L = ["Endophyte trait analysis", "========================", "",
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
      " - Biosafety: many ARG/efflux KOs are intrinsic housekeeping genes of Bacillus and Gram-negatives",
      "   (e.g. class A beta-lactamase penP in B. subtilis/cereus). Presence = potential, not acquired",
      "   resistance; check the genus carrying each gene in TRAIT_gene_by_genus.tsv.",
      " - 'detected' = CPM > 0 in that sample. With one sample per tissue no test is possible;",
      "   differences between tissues are observations.",
      " - 'unclassified' genus = genes found by translated search, not linked to a species.",
      " - Check the KEGG_name column of TRAIT_KO_table.tsv: it should match the gene."]
if not have_strat: L.append(" - Stratified table not found: no genus contribution.")
missing = [k for k in KO2 if kegg and k not in kegg]
if missing: L.append(" - KOs not in the KEGG cache (check them): " + ", ".join(missing))
open(os.path.join(out, "TRAIT_summary.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L[7:]))
PY_EOF
python3 "$PY" "$UNS" "${STR:-}" "${NAM:-}" "$OUT"
rm -f "$PY"
# ---- everything the R script needs into RES/Traits/ForR/ (copy this folder to Windows)
R_DIR="$OUT/ForR"; mkdir -p "$R_DIR"
cp -f "$OUT"/TRAIT_*.tsv "$OUT"/TRAIT_summary.txt "$R_DIR/"
SELF_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
nR=0
for r in "$SELF_DIR"/*Trait*.R "$RES"/*Trait*.R; do [[ -e "$r" ]] && cp -f "$r" "$R_DIR/" && nR=$((nR+1)) || true; done
log "ForR ready: $R_DIR (trait tables + $nR R script(s))"
(( nR > 0 )) || log "  Put Indigo_Traits_figures.R beside Endophyte_traits.sh to copy it into ForR automatically."

log "===== Done. Results in $OUT ====="
log "  TRAIT_summary.txt  - read this first"
log "  TRAIT_KO_table.tsv, TRAIT_category_summary.tsv, TRAIT_genus_contribution.tsv, TRAIT_gene_by_genus.tsv"
log "NEXT: copy $R_DIR to the laptop, open Indigo_Traits_figures.R, set DATA_DIR to that folder and run it."
