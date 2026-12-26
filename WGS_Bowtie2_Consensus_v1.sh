#!/usr/bin/env bash
# ============================================================
# Project       : WGS Reference-Based Alignment & Consensus Genome
# Description   : Trimmed reads -> Bowtie2 -> SAMtools -> BCFtools -> Consensus FASTA
# Author        : Md. Al Hadi Islam
# Based on      : a training protocol by Ali Ahsan Setu
# Version       : 1.0.0
# License       : MIT
# ============================================================
#
# Usage:
#   conda activate wgs_consensus
#   ./WGS_Bowtie2_Consensus_v1.sh [options] *.fastq.gz
#   (run in the same folder as the QC pipeline; trimmed reads are picked up
#    automatically from WGS_QC_results/02_trimmed/paired/)
#
# Options:
#   -h, --help          Show help
#   -t, --threads N     Threads (default: 16)
#   -r, --ref FILE      Use your own reference FASTA instead of downloading one
#
# Input : For every <sample>_R1.fastq.gz given, the script uses the TRIMMED pair
#         WGS_QC_results/02_trimmed/paired/<sample>_R1_paired.fastq.gz + _R2_paired
#         (trimmed files can also be given directly)
#
# Steps (all automatic, one command):
#   1. Reference   : download (NCBI) + samtools faidx + bowtie2-build index
#   2. Alignment   : Bowtie2 maps reads to the reference -> sorted, indexed BAM
#   3. BAM stats   : mapping rate, depth and breadth of coverage
#   4. Variants    : bcftools mpileup + call -> normalise -> filter (VCF)
#   5. Masking     : positions with depth < MIN_DEPTH become N
#   6. Consensus   : bcftools consensus -> <sample>_consensus.fasta
#   7. Report      : MultiQC + summary table + all consensus in one FASTA
#
# Output (Consensus_results/):
#   00_reference/      Reference FASTA, .fai and Bowtie2 index
#   01_alignment/      <sample>.sorted.bam + .bai
#   02_stats/          Bowtie2 logs, flagstat, coverage, samtools stats
#   03_variants/       raw / normalised / filtered VCF
#   04_consensus/      low-coverage BED + <sample>_consensus.fasta
#   05_multiqc/        multiqc_report.html
#   all_consensus.fasta  All samples together (ready for MAFFT / phylogeny)
#   consensus_summary.tsv, pipeline.log
# ============================================================

set -o pipefail

##################################################
### CONFIGURATION - EDIT THESE PARAMETERS FIRST ##
##################################################
THREADS=16

# Reference genome (SARS-CoV-2 Wuhan-Hu-1). Downloaded automatically if missing.
REF_ACC="NC_045512.2"
REF=""                          # leave empty to download REF_ACC, or give a path with -r

# Quality thresholds (workshop defaults)
MIN_MAPQ=20                     # ignore reads with mapping quality below this
MIN_BASEQ=20                    # ignore bases with quality below this
MIN_QUAL=20                     # keep variants with QUAL >= this
MIN_DEPTH=10                    # keep variants / unmask positions with depth >= this
MAX_DEPTH=10000                 # mpileup depth cap (default 250 is too low for amplicon data)
PLOIDY=1                        # haploid: virus / bacteria

# Where the QC pipeline wrote the trimmed paired reads
TRIMMED_DIR="WGS_QC_results/02_trimmed/paired"

OUTDIR="Consensus_results"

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
  sed -n '2,46p' "$0" | sed 's/^# \{0,1\}//'
  exit 0
}

create_directories() {
  mkdir -p "${OUTDIR}"/{00_reference,01_alignment,02_stats,03_variants,04_consensus,05_multiqc}
}

check_tools() {
  banner "STEP 0: Checking tools"
  for tool in bowtie2 bowtie2-build samtools bcftools seqkit multiqc; do
    if command -v "$tool" &>/dev/null; then
      ok "$tool found"
    else
      die "$tool not found. Run: conda activate wgs_consensus"
    fi
  done
}

prepare_reference() {
  banner "STEP 1: Reference genome (download, index)"
  if [ -z "$REF" ]; then
    REF="${OUTDIR}/00_reference/${REF_ACC}.fasta"
    if [ ! -s "$REF" ]; then
      log "Downloading ${REF_ACC} from NCBI..."
      wget -q --show-progress -O "$REF" \
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${REF_ACC}&rettype=fasta&retmode=text" \
        2>&1 | tee -a "$LOG"
      grep -q '^>' "$REF" || die "Download failed. Put a reference FASTA here and use -r: $REF"
    fi
  fi
  [ -s "$REF" ] || die "Reference not found: $REF"
  ok "Reference: $REF"
  seqkit stats -T "$REF" | fmt_table | tee -a "$LOG"
  grep '^>' "$REF" | tee -a "$LOG"

  # FASTA index (.fai): lets samtools/bcftools jump to any position quickly
  samtools faidx "$REF" || die "samtools faidx failed"

  # Bowtie2 index: built once, reused on later runs
  IDX="${OUTDIR}/00_reference/ref_index"
  if [ -s "${IDX}.1.bt2" ]; then
    ok "Bowtie2 index already exists: ${IDX}.*.bt2"
  else
    log "Building Bowtie2 index..."
    bowtie2-build --threads "$THREADS" "$REF" "$IDX" > "${OUTDIR}/02_stats/bowtie2_build.log" 2>&1 \
      || die "bowtie2-build failed (see ${OUTDIR}/02_stats/bowtie2_build.log)"
    ok "Bowtie2 index built: ${IDX}.*.bt2"
  fi
}

run_alignment() {   # $1 = sample, $2 = R1, $3 = R2
  local s=$1 r1=$2 r2=$3
  local BAM="${OUTDIR}/01_alignment/${s}.sorted.bam"
  local BLOG="${OUTDIR}/02_stats/${s}_bowtie2.log"

  log "Bowtie2: mapping ${s} to the reference"
  bowtie2 --very-sensitive -p "$THREADS" \
    --rg-id "$s" --rg "SM:${s}" --rg "PL:ILLUMINA" \
    -x "$IDX" -1 "$r1" -2 "$r2" 2> "$BLOG" \
    | samtools sort -@ "$THREADS" -o "$BAM" - 2>> "$LOG"
  local st=("${PIPESTATUS[@]}")
  [ "${st[0]}" -eq 0 ] || die "Bowtie2 failed for ${s} (see $BLOG)"
  [ "${st[1]}" -eq 0 ] || die "samtools sort failed for ${s}"
  tee -a "$LOG" < "$BLOG"

  samtools index "$BAM" || die "samtools index failed for ${s}"
  ok "Sorted + indexed BAM: $BAM"
}

run_bam_stats() {   # $1 = sample
  local s=$1 BAM="${OUTDIR}/01_alignment/${1}.sorted.bam"
  samtools flagstat "$BAM" > "${OUTDIR}/02_stats/${s}_flagstat.txt"
  samtools stats    "$BAM" > "${OUTDIR}/02_stats/${s}_samtools_stats.txt"
  samtools coverage "$BAM" > "${OUTDIR}/02_stats/${s}_coverage.txt"
  log "Coverage of ${s} (coverage = % of genome covered, meandepth = average reads per base):"
  cut -f1,3,4,5,6,7,9 "${OUTDIR}/02_stats/${s}_coverage.txt" | fmt_table | tee -a "$LOG"
}

run_variants() {   # $1 = sample
  local s=$1 BAM="${OUTDIR}/01_alignment/${1}.sorted.bam" V="${OUTDIR}/03_variants/${1}"

  log "bcftools mpileup + call (ploidy ${PLOIDY}, MAPQ >= ${MIN_MAPQ}, base Q >= ${MIN_BASEQ})"
  bcftools mpileup -Ou -f "$REF" -q "$MIN_MAPQ" -Q "$MIN_BASEQ" -d "$MAX_DEPTH" \
      -a FORMAT/AD,FORMAT/DP "$BAM" 2>> "$LOG" \
    | bcftools call --ploidy "$PLOIDY" -mv -Oz -o "${V}_raw.vcf.gz" 2>> "$LOG"
  [ "${PIPESTATUS[1]}" -eq 0 ] || die "Variant calling failed for ${s}"
  bcftools index -f "${V}_raw.vcf.gz"

  # Normalise: left-align indels and split multi-allelic sites
  bcftools norm -f "$REF" -m -any -Oz -o "${V}_norm.vcf.gz" "${V}_raw.vcf.gz" 2>> "$LOG" \
    || die "bcftools norm failed for ${s}"
  bcftools index -f "${V}_norm.vcf.gz"

  # Filter: keep confident variants with enough reads
  bcftools view -i "QUAL>=${MIN_QUAL} && FORMAT/DP>=${MIN_DEPTH}" \
      -Oz -o "${V}_filtered.vcf.gz" "${V}_norm.vcf.gz" || die "bcftools view failed for ${s}"
  bcftools index -f "${V}_filtered.vcf.gz"

  local nraw nfilt
  nraw=$(bcftools view -H "${V}_raw.vcf.gz" | wc -l)
  nfilt=$(bcftools view -H "${V}_filtered.vcf.gz" | wc -l)
  ok "Variants: ${nraw} raw -> ${nfilt} after filtering"
  log "Filtered variants of ${s} (first 25 shown):"
  { echo -e "POS\tREF\tALT\tTYPE\tQUAL\tDEPTH"
    bcftools query -f '%POS\t%REF\t%ALT\t%TYPE\t%QUAL\t[%DP]\n' "${V}_filtered.vcf.gz" \
      | awk 'BEGIN{OFS="\t"}{ $5=sprintf("%.0f",$5); print }' | head -25
  } | fmt_table | tee -a "$LOG"
}

run_mask_and_consensus() {   # $1 = sample
  local s=$1 BAM="${OUTDIR}/01_alignment/${1}.sorted.bam"
  local BED="${OUTDIR}/04_consensus/${1}_low_coverage.bed"
  local FA="${OUTDIR}/04_consensus/${1}_consensus.fasta"

  # samtools depth -aa reports every position (also depth 0); awk joins
  # neighbouring low-depth positions into BED intervals (0-based start, end)
  samtools depth -aa -q "$MIN_BASEQ" -Q "$MIN_MAPQ" "$BAM" \
    | awk -v min="$MIN_DEPTH" 'BEGIN{OFS="\t"}
        $3 < min {
          if ($1 == c && $2 == e + 1) { e = $2 }
          else { if (c != "") print c, s, e; c = $1; s = $2 - 1; e = $2 }
        }
        END { if (c != "") print c, s, e }' > "$BED"
  local masked
  masked=$(awk '{n += $3 - $2} END {print n + 0}' "$BED")
  log "Low-coverage positions (depth < ${MIN_DEPTH}) to mask with N: ${masked} bp in $(wc -l < "$BED") region(s)"

  # Apply filtered variants to the reference, mask low-coverage regions, rename header
  bcftools consensus -f "$REF" -s "$s" -m "$BED" "${OUTDIR}/03_variants/${s}_filtered.vcf.gz" 2>> "$LOG" \
    | sed "1s/^>.*/>${s}/" > "$FA"
  [ "${PIPESTATUS[0]}" -eq 0 ] || die "bcftools consensus failed for ${s}"
  ok "Consensus genome: $FA"
}

run_multiqc() {
  banner "STEP 7: MultiQC - alignment report"
  multiqc -f -o "${OUTDIR}/05_multiqc" "${OUTDIR}/02_stats" 2>&1 | tee -a "$LOG"
  ok "Report -> ${OUTDIR}/05_multiqc/multiqc_report.html"
}

consensus_summary() {
  banner "SUMMARY: alignment and consensus per sample"
  local out="${OUTDIR}/consensus_summary.tsv"
  echo -e "Sample\tRead_pairs\tAligned_%\tMean_depth\tGenome_covered_%\tVariants\tMasked_bp\tConsensus_length\tN_%" > "$out"
  for s in "${SAMPLES[@]}"; do
    local pairs rate depth breadth nvar masked len npct
    pairs=$(awk 'NR==1{print $1}' "${OUTDIR}/02_stats/${s}_bowtie2.log")
    rate=$(grep "overall alignment rate" "${OUTDIR}/02_stats/${s}_bowtie2.log" | awk '{print $1}')
    depth=$(awk 'NR==2{printf "%.0f", $7}' "${OUTDIR}/02_stats/${s}_coverage.txt")
    breadth=$(awk 'NR==2{printf "%.2f", $6}' "${OUTDIR}/02_stats/${s}_coverage.txt")
    nvar=$(bcftools view -H "${OUTDIR}/03_variants/${s}_filtered.vcf.gz" | wc -l)
    masked=$(awk '{n += $3 - $2} END {print n + 0}' "${OUTDIR}/04_consensus/${s}_low_coverage.bed")
    read -r len npct < <(seqkit fx2tab -n -l -B N "${OUTDIR}/04_consensus/${s}_consensus.fasta" \
                         | awk -F'\t' '{printf "%s %.2f\n", $2, $3}')
    echo -e "${s}\t${pairs}\t${rate}\t${depth}\t${breadth}\t${nvar}\t${masked}\t${len}\t${npct}" >> "$out"
  done
  fmt_table < "$out" | tee -a "$LOG"

  # All consensus genomes in one file, ready for MAFFT / phylogeny
  cat "${OUTDIR}"/04_consensus/*_consensus.fasta > "${OUTDIR}/all_consensus.fasta"
  ok "All consensus sequences -> ${OUTDIR}/all_consensus.fasta"
}

main() {
  while [[ $# -gt 0 ]]; do
    case "$1" in
      -h|--help)    usage ;;
      -t|--threads) THREADS=$2; shift 2 ;;
      -r|--ref)     REF=$2; shift 2 ;;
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
  banner "WGS Bowtie2 Consensus Pipeline v1.0.0 | Threads: $THREADS | Started: $(date)"

  check_tools

  # Collect samples: from each R1 file find the TRIMMED R1/R2 pair
  #   SRR..._R1.fastq.gz         -> WGS_QC_results/02_trimmed/paired/SRR..._R1_paired.fastq.gz
  #   SRR..._R1_paired.fastq.gz  -> used as it is
  SAMPLES=(); R1S=(); R2S=()
  for f in "$@"; do
    if [[ "$f" == *_R1_paired.fastq.gz ]]; then
      s=$(basename "$f" _R1_paired.fastq.gz); r1="$f"
    elif [[ "$f" == *_R1.fastq.gz ]]; then
      s=$(basename "$f" _R1.fastq.gz); r1="${TRIMMED_DIR}/${s}_R1_paired.fastq.gz"
    else
      continue
    fi
    r2="${r1%_R1_paired.fastq.gz}_R2_paired.fastq.gz"
    if [ ! -f "$r1" ] || [ ! -f "$r2" ]; then
      warn "Trimmed reads for ${s} not found (${r1}). Run the QC pipeline first. Skipping."
      continue
    fi
    # gzip -t tests the files are complete (an interrupted run leaves broken files)
    if ! gzip -t "$r1" 2>/dev/null || ! gzip -t "$r2" 2>/dev/null; then
      warn "Trimmed files of ${s} are incomplete or corrupt. Re-run the QC pipeline for it. Skipping."
      continue
    fi
    SAMPLES+=("$s"); R1S+=("$r1"); R2S+=("$r2")
    ok "Sample found: ${s}  ->  ${r1} (+ R2)"
  done
  [ ${#SAMPLES[@]} -eq 0 ] && die "No trimmed read pairs found in ${TRIMMED_DIR}/"

  prepare_reference

  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    banner "SAMPLE ${s}  |  STEP 2-3: Bowtie2 alignment + BAM statistics"
    run_alignment "$s" "${R1S[$i]}" "${R2S[$i]}"
    run_bam_stats "$s"
    banner "SAMPLE ${s}  |  STEP 4: Variant calling (BCFtools)"
    run_variants "$s"
    banner "SAMPLE ${s}  |  STEP 5-6: Low-coverage masking + consensus"
    run_mask_and_consensus "$s"
  done

  run_multiqc
  consensus_summary

  banner "Pipeline finished in $((SECONDS/60)) min $((SECONDS%60)) sec"
  ok "Consensus FASTA: ${OUTDIR}/04_consensus/  |  Report: ${OUTDIR}/05_multiqc/multiqc_report.html"
}

main "$@"
