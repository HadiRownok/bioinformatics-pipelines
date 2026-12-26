#!/usr/bin/env bash
# ============================================================
# Project       : WGS Trimmomatic Adapter Removal, Quality Control & FastQ Analysis
# Description   : Raw FastQC -> Trimmomatic -> Trimmed FastQC -> SeqKit stats -> MultiQC
# Author        : Md. Al Hadi Islam
# Based on      : a training protocol by Ali Ahsan Setu
# Version       : 1.0.0
# License       : MIT
# ============================================================
#
# Usage:
#   conda activate wgs_qc
#   ./WGS_QC_Trimmomatic_v1.sh [options] *.fastq.gz
#
# Options:
#   -h, --help        Show help
#   -t, --threads N   Threads (default: 16)
#
# Input : Paired-end files named <sample>_R1.fastq.gz and <sample>_R2.fastq.gz
#
# Steps (all automatic, one command):
#   1. FastQ inspection : FASTQ format, Phred quality, read count, R1/R2 pairing
#   2. FastQC (raw)     : quality control before trimming
#   3. Trimmomatic      : adapter removal + quality trimming
#   4. FastQC (trimmed) : quality control after trimming
#   5. SeqKit stats     : FastQ analysis, before vs after
#   6. MultiQC          : one combined report
#
# Output (WGS_QC_results/):
#   01_fastqc_raw/       FastQC on raw reads
#   02_trimmed/paired/   Trimmed paired reads (use these downstream)
#   02_trimmed/unpaired/ Reads whose mate was dropped
#   02_trimmed/logs/     Trimmomatic logs
#   03_fastqc_trimmed/   FastQC on trimmed reads
#   04_seqkit_stats/     Read stats before vs after
#   05_multiqc/          multiqc_report.html (all samples, one page)
#   trimming_summary.tsv Read survival per sample
#   pipeline.log         Full run log
# ============================================================

set -o pipefail
export _JAVA_OPTIONS="-Xmx16g"   # more Java memory for Trimmomatic/FastQC

##################################################
### CONFIGURATION - EDIT THESE PARAMETERS FIRST ##
##################################################
THREADS=16

# Adapter file (bundled with conda's trimmomatic)
#   Nextera / Illumina DNA Prep / COVIDSeq -> NexteraPE-PE.fa
#   TruSeq library                         -> TruSeq3-PE-2.fa
ADAPTER_NAME="NexteraPE-PE.fa"
ADAPTERS_FILE="${CONDA_PREFIX}/share/trimmomatic/adapters/${ADAPTER_NAME}"

# Trimmomatic parameters
ILLUMINACLIP_PARAMS="2:30:10:2:True"   # seedMismatch:palindromeClip:simpleClip:minAdapterLen:keepBothReads
LEADING=3                              # cut bases from the start while Q < 3
TRAILING=3                             # cut bases from the end while Q < 3
SLIDINGWINDOW="4:20"                   # 4-base window, cut when mean Q < 20
MINLEN=36                              # drop reads shorter than 36 bp

OUTDIR="WGS_QC_results"

##################################################
### MAIN SCRIPT - EDIT BELOW CAREFULLY         ###
##################################################

RED='\033[1;31m'; GREEN='\033[1;32m'; YELLOW='\033[1;33m'
BLUE='\033[1;34m'; CYAN='\033[1;36m'; RESET='\033[0m'

LOG="${OUTDIR}/pipeline.log"

log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')]${RESET} $*" | tee -a "$LOG"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔ $*${RESET}" | tee -a "$LOG"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] ! $*${RESET}" | tee -a "$LOG"; }
die()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘ $*${RESET}" | tee -a "$LOG"; exit 1; }

banner() {
  echo -e "\n${BLUE}============================================================${RESET}" | tee -a "$LOG"
  echo -e "${BLUE}  $*${RESET}" | tee -a "$LOG"
  echo -e "${BLUE}============================================================${RESET}" | tee -a "$LOG"
}

# Pretty table if 'column' exists, else plain tab-separated
fmt_table() {
  if command -v column &>/dev/null; then column -t -s $'\t'; else cat; fi
}

usage() {
  sed -n '2,40p' "$0" | sed 's/^# \{0,1\}//'
  exit 0
}

create_directories() {
  mkdir -p "${OUTDIR}"/{01_fastqc_raw,02_trimmed/{paired,unpaired,logs},03_fastqc_trimmed,04_seqkit_stats,05_multiqc}
}

check_tools() {
  banner "STEP 0: Checking tools & adapter file"
  for tool in fastqc trimmomatic seqkit multiqc; do
    if command -v "$tool" &>/dev/null; then
      ok "$tool found"
    else
      die "$tool not found. Run: conda activate wgs_qc"
    fi
  done

  # Fallback: search for the adapter file anywhere inside the conda env
  if [ ! -f "$ADAPTERS_FILE" ]; then
    warn "Adapter not at default path, searching inside conda env..."
    ADAPTERS_FILE=$(find "$CONDA_PREFIX" -name "$ADAPTER_NAME" 2>/dev/null | head -1)
  fi
  [ -f "$ADAPTERS_FILE" ] || die "Adapter file ${ADAPTER_NAME} not found"
  ok "Adapter file: $ADAPTERS_FILE"
}

run_fastqc() {   # $1 = label, $2 = output dir, rest = files
  local label=$1 outdir=$2; shift 2
  log "FastQC (${label}) on: $*"
  fastqc -t "$THREADS" --outdir "$outdir" "$@" 2>&1 | tee -a "$LOG"
  [ "${PIPESTATUS[0]}" -eq 0 ] || die "FastQC failed (${label})"
  ok "FastQC (${label}) done -> $outdir"
}

run_trimmomatic() {   # $1 = sample
  local s=$1
  local R1="${s}_R1.fastq.gz" R2="${s}_R2.fastq.gz"
  local P1="${OUTDIR}/02_trimmed/paired/${s}_R1_paired.fastq.gz"
  local P2="${OUTDIR}/02_trimmed/paired/${s}_R2_paired.fastq.gz"
  local U1="${OUTDIR}/02_trimmed/unpaired/${s}_R1_unpaired.fastq.gz"
  local U2="${OUTDIR}/02_trimmed/unpaired/${s}_R2_unpaired.fastq.gz"
  local TLOG="${OUTDIR}/02_trimmed/logs/${s}_trimmomatic.log"

  log "Trimmomatic on ${s}"
  log "Steps: ILLUMINACLIP -> LEADING:${LEADING} -> TRAILING:${TRAILING} -> SLIDINGWINDOW:${SLIDINGWINDOW} -> MINLEN:${MINLEN}"

  trimmomatic PE -threads 8 -phred33 \
    "$R1" "$R2" "$P1" "$U1" "$P2" "$U2" \
    ILLUMINACLIP:"$ADAPTERS_FILE":"$ILLUMINACLIP_PARAMS" \
    LEADING:"$LEADING" \
    TRAILING:"$TRAILING" \
    SLIDINGWINDOW:"$SLIDINGWINDOW" \
    MINLEN:"$MINLEN" \
    2>&1 | tee "$TLOG" | tee -a "$LOG"

  [ "${PIPESTATUS[0]}" -eq 0 ] || die "Trimmomatic failed for ${s} (see $TLOG)"
  ok "Trimmomatic done for ${s}"
}

inspect_fastq() {
  banner "STEP 1: FastQ file inspection (format, quality, read count, pairing)"
  for s in "${SAMPLES[@]}"; do
    local R1="${s}_R1.fastq.gz" R2="${s}_R2.fastq.gz"
    log "Sample: ${s}"
    echo -e "${YELLOW}--- First read of ${R1} (one read = 4 lines) ---${RESET}" | tee -a "$LOG"
    mapfile -t rec < <(zcat "$R1" 2>/dev/null | head -4)
    local seq="${rec[1]}" qual="${rec[3]}"
    [ ${#seq} -gt 70 ] && seq="${seq:0:70}..."
    [ ${#qual} -gt 70 ] && qual="${qual:0:70}..."
    {
      echo "  Line 1 (Header)   : ${rec[0]}"
      echo "  Line 2 (Sequence) : ${seq}"
      echo "  Line 3 (Separator): ${rec[2]}"
      echo "  Line 4 (Quality)  : ${qual}"
      echo "  Read length       : ${#rec[1]} bp"
    } | tee -a "$LOG"

    # Decode the first 10 quality characters into Phred scores (Q = ASCII - 33)
    local q="${rec[3]:0:10}" decoded="" i c
    for (( i=0; i<${#q}; i++ )); do
      c="${q:$i:1}"
      decoded+="${c}=Q$(( $(printf '%d' "'$c") - 33 ))  "
    done
    {
      echo "  Phred (first 10)  : ${decoded}"
      echo "  (Q = ASCII - 33;  Q20 = 99% accurate base,  Q30 = 99.9% accurate base)"
    } | tee -a "$LOG"

    # Read count + pairing check
    local n1 n2
    n1=$(seqkit stats -T "$R1" | awk -F'\t' 'NR==2{print $4}')
    n2=$(seqkit stats -T "$R2" | awk -F'\t' 'NR==2{print $4}')
    echo "  Reads in R1: ${n1}   Reads in R2: ${n2}" | tee -a "$LOG"
    if [ "$n1" = "$n2" ]; then
      ok "R1 and R2 have the same number of reads -> properly paired"
    else
      warn "R1 and R2 read counts differ -> files may not be paired correctly"
    fi
    echo | tee -a "$LOG"
  done
}

run_seqkit_stats() {
  banner "STEP 5: FastQ analysis - read statistics (before vs after)"
  local out="${OUTDIR}/04_seqkit_stats/read_stats.tsv"
  seqkit stats -a -T -j "$THREADS" "${RAW_FILES[@]}" "${OUTDIR}"/02_trimmed/paired/*.fastq.gz > "$out"
  # Show key columns by name (works across seqkit versions)
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i ~ /^(file|num_seqs|sum_len|min_len|avg_len|max_len|Q20\(%\)|Q30\(%\)|GC\(%\))$/) k[++n]=i}}
              {line=$k[1]; for(j=2;j<=n;j++) line=line"\t"$k[j]; print line}' "$out" | \
    sed 's#'"${OUTDIR}"'/02_trimmed/paired/##' | fmt_table | tee -a "$LOG"
  ok "Full stats saved -> $out"
}

run_multiqc() {
  banner "STEP 6: MultiQC - combined report"
  multiqc -f -o "${OUTDIR}/05_multiqc" \
    "${OUTDIR}/01_fastqc_raw" "${OUTDIR}/02_trimmed/logs" "${OUTDIR}/03_fastqc_trimmed" \
    2>&1 | tee -a "$LOG"
  ok "Report -> ${OUTDIR}/05_multiqc/multiqc_report.html"
}

trimming_summary() {
  banner "SUMMARY: Trimmomatic read survival"
  local out="${OUTDIR}/trimming_summary.tsv"
  echo -e "Sample\tInput_Pairs\tBoth_Surviving\tForward_Only\tReverse_Only\tDropped" > "$out"
  for s in "${SAMPLES[@]}"; do
    grep "Input Read Pairs" "${OUTDIR}/02_trimmed/logs/${s}_trimmomatic.log" | \
      awk -v s="$s" '{print s"\t"$4"\t"$7" "$8"\t"$12" "$13"\t"$17" "$18"\t"$20" "$21}' >> "$out"
  done
  fmt_table < "$out" | tee -a "$LOG"
}

main() {
  while [[ $# -gt 0 ]]; do
    case "$1" in
      -h|--help)    usage ;;
      -t|--threads) THREADS=$2; shift 2 ;;
      *)            break ;;
    esac
  done
  if [ $# -eq 0 ]; then
    echo -e "${RED}Error: no input files given${RESET}"
    usage
  fi

  create_directories
  : > "$LOG"
  SECONDS=0
  banner "WGS QC Pipeline v1.0.0 | Threads: $THREADS | Started: $(date)"

  check_tools

  # Collect samples: only *_R1.fastq.gz are used; the matching _R2 is found automatically
  SAMPLES=(); RAW_FILES=()
  for f in "$@"; do
    [[ "$f" == *_R1.fastq.gz ]] || continue
    s=$(basename "$f" _R1.fastq.gz)
    if [ ! -f "${s}_R2.fastq.gz" ]; then warn "Missing R2 for ${s}, skipping"; continue; fi
    SAMPLES+=("$s"); RAW_FILES+=("${s}_R1.fastq.gz" "${s}_R2.fastq.gz")
    ok "Sample found: ${s}  (R1 + R2)"
  done
  [ ${#SAMPLES[@]} -eq 0 ] && die "No valid paired samples found (need *_R1.fastq.gz + *_R2.fastq.gz)"

  inspect_fastq

  banner "STEP 2: FastQC on RAW reads (quality control before trimming)"
  run_fastqc "raw" "${OUTDIR}/01_fastqc_raw" "${RAW_FILES[@]}"

  banner "STEP 3: Trimmomatic - adapter & quality trimming"
  for s in "${SAMPLES[@]}"; do run_trimmomatic "$s"; done

  banner "STEP 4: FastQC on TRIMMED reads (quality control after trimming)"
  run_fastqc "trimmed" "${OUTDIR}/03_fastqc_trimmed" "${OUTDIR}"/02_trimmed/paired/*.fastq.gz

  run_seqkit_stats
  run_multiqc
  trimming_summary

  banner "Pipeline finished in $((SECONDS/60)) min $((SECONDS%60)) sec"
  ok "Open in browser: ${OUTDIR}/05_multiqc/multiqc_report.html"
}

main "$@"
