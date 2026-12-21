#!/usr/bin/env bash
# TF footprinting and TF-TF network from (uli)ATAC-seq with TOBIAS, following Bentsen et al. 2020
# (Nat Commun 11:4267, "ATAC-seq footprinting unravels kinetics of transcription factor binding
# during zygotic genome activation"; Methods "TF network").
#
# Needs ATAC-seq (Tn5 insertion sites in open chromatin). CUT&Tag BAMs are NOT suitable: Tn5 is
# tethered to the antibody, so the cut pattern reflects H4K16ac nucleosomes, not TF footprints.
#
# Steps
#   0  check inputs: sample sheet, BAMs, genome FASTA (same chromosome names), tools
#   1  peaks: MACS2 per sample (--nomodel --shift -100 --extsize 200 --broad, as in the paper),
#      union of all conditions, main chromosomes, blacklist removed
#   2  replicates merged per condition; TOBIAS ATACorrect (Tn5 bias correction)
#   3  TOBIAS FootprintScores (= ScoreBigwig) per condition
#   4  TOBIAS BINDetect: all motifs, all conditions together (bound/unbound sites + differential
#      binding). Motifs: JASPAR 2024 CORE vertebrates non-redundant (downloaded if missing)
#   5  bound sites -> target genes (TSS -10 kb / +1 kb, as UROPA in the paper)
#   6  network tables + plots (tobias_network.py): edge TF A -> TF B in a condition when A has a
#      bound site in B's promoter window and (if EXPR is given) both genes are expressed there
#
# Sample sheet (SAMPLES, one line per BAM: condition  BAM). BAMs: deduplicated, MAPQ-filtered,
# NOT Tn5-shifted (ATACorrect shifts reads itself), e.g. snakePipes ATAC-seq filtered_bam/*.bam.
#   SAMPLES="
#   SCR    /path/ATAC-seq/filtered_bam/SCR_Morula_Rep1.filtered.bam
#   SCR    /path/ATAC-seq/filtered_bam/SCR_Morula_Rep2.filtered.bam
#   siMOF  /path/ATAC-seq/filtered_bam/siMOF_Morula_Rep1.filtered.bam
#   " bash tobias.sh
# or put those lines in a file:  SAMPLES_FILE=atac_samples.txt bash tobias.sh
# Do not know where the BAMs are? ATACDIR=/path/to/analysis STEPS=0 bash tobias.sh lists them.
#
# Optional expression filter (recommended, as in the paper): EXPR=table.tsv, first column gene
# symbol or Ensembl gene id, one column per condition (header = condition names), TPM or
# normalized counts; a gene is expressed when value >= EXPR_MIN (default 1).
#
#   STEPS=0 bash tobias.sh          # check inputs
#   bash tobias.sh                  # everything (hours: ATACorrect and BINDetect are the slow ones)
#   STEPS="5 6" EXPR=tpm.tsv bash tobias.sh   # redo only the network, e.g. with expression
#
# Network from a BINDetect run you already have (no BAMs needed; conditions are read from
# bindetect_results.txt, or give COND_NAMES="A B"):
#   BINDETECT=/path/footprints/BINDetect OUT=/path/tobias_network STEPS="5 6" bash tobias.sh
#
# BINDetect on a small set of peaks (e.g. differential peaks): MODE=diff. Then each peak goes to its
# nearest gene at any distance (MAXDIST= to cap it, bp) and every gene counts as a target, not only
# TFs: the result is TF -> gene for those regions, not a genome-wide TF-TF network.
#   MODE=diff BINDETECT=/path/BINDetect/Morula OUT=/path/tf_network/Morula_diff STEPS="5 6" bash tobias.sh
#   (separately: ASSIGN=window|nearest, TARGETS=tf|all)
#
# Output: $OUT (default $PROJ/tobias)/{peaks,merged,atacorrect,footprints,bindetect,network,tables,plots}
set -euo pipefail

PROJ=/data/akhtar/group6/erikson_for_babesh/20261119_project4099_4100_4115_CaT_cpikein
OUT=${OUT:-$PROJ/tobias}
STEPS=${STEPS:-"0 1 2 3 4 5 6"}
THREADS=${THREADS:-8}
ORG=${ORG:-/data/repository/organisms/GRCm38_ensembl}
GENOME=${GENOME:-$ORG/genome_fasta/genome.fa}
GTF=${GTF:-$ORG/gencode/m19/genes.gtf}
BLACKLIST=${BLACKLIST:-$ORG/DKFZ/GRCm38_General_readAttractingRegions.UseThisOne.bed}
BINDETECT_SET=${BINDETECT:-}
BINDETECT=${BINDETECT:-$OUT/bindetect}   # BINDetect output folder (existing one: skip steps 1-4)
MOTIFS=${MOTIFS:-$OUT/ref/JASPAR2024_CORE_vertebrates_non-redundant.jaspar}
MOTIFS_URL=${MOTIFS_URL:-https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt}
GSIZE=${GSIZE:-mm}
UP=${UP:-10000}          # promoter window: UP bp upstream ...
DOWN=${DOWN:-1000}       # ... to DOWN bp downstream of each TSS
MODE=${MODE:-}           # diff = ASSIGN=nearest TARGETS=all
[[ $MODE == diff ]] && { ASSIGN=${ASSIGN:-nearest}; TARGETS=${TARGETS:-all}; }
ASSIGN=${ASSIGN:-window} # window: bound site inside TSS -UP/+DOWN; nearest: peak -> nearest TSS
TARGETS=${TARGETS:-tf}   # tf: edges only to TF genes (TF-TF network); all: to every gene
MAXDIST=${MAXDIST:-0}    # nearest: ignore peaks farther than this from any TSS (0 = no limit)
[[ $ASSIGN == window || $ASSIGN == nearest ]] || { echo "ERROR: ASSIGN must be window or nearest" >&2; exit 1; }
[[ $TARGETS == tf || $TARGETS == all ]] || { echo "ERROR: TARGETS must be tf or all" >&2; exit 1; }
EXPR=${EXPR:-}
EXPR_MIN=${EXPR_MIN:-1}
TOP=${TOP:-40}           # TFs drawn per network plot
SAMPLES=${SAMPLES:-}
[[ -n ${SAMPLES_FILE:-} ]] && SAMPLES=$(cat "$SAMPLES_FILE")

HERE=$(cd "$(dirname "$0")" && pwd)
NP=$HERE/tobias_network.py
die() { echo "ERROR: $*" >&2; exit 1; }
has_step() { [[ " $STEPS " == *" $1 "* ]]; }
load_module() {   # try the cluster's environment modules for a missing tool (several names)
  if ! type module >/dev/null 2>&1; then
    for f in /etc/profile.d/modules.sh /etc/profile.d/lmod.sh /usr/share/lmod/lmod/init/bash \
             /usr/share/Modules/init/bash; do
      [[ -f $f ]] && { set +u; source "$f" >/dev/null 2>&1 || true; set -u; break; }
    done
  fi
  type module >/dev/null 2>&1 || return 0
  local cmd=$1; shift
  for m in "$@"; do
    command -v "$cmd" >/dev/null && break
    set +eu; module load "$m" >/dev/null 2>&1; set -eu
    command -v "$cmd" >/dev/null && echo "   (module load $m)"
  done
  return 0
}
command -v samtools >/dev/null || load_module samtools samtools
command -v bedtools >/dev/null || load_module bedtools bedtools
command -v TOBIAS   >/dev/null || load_module TOBIAS tobias TOBIAS
if ! command -v macs2 >/dev/null && ! command -v macs3 >/dev/null; then load_module macs2 macs2 MACS2; fi
if ! command -v macs2 >/dev/null && ! command -v macs3 >/dev/null; then load_module macs3 macs3 MACS3; fi
MACS=$(command -v macs2 || command -v macs3 || true)
need() {
  for t in "$@"; do
    command -v "$t" >/dev/null || die "$t not in PATH. Easiest: a conda env with everything:
       conda create -n tobias -c conda-forge -c bioconda tobias macs2 samtools bedtools matplotlib
       conda activate tobias"
  done
}
need samtools bedtools python3 awk sort
mkdir -p "$OUT"/{ref,peaks/macs,merged,atacorrect,footprints,bindetect,network,tables,plots,tmp}

# ---------------------------------------------------------------------------------------------
CON=(); BAM=()
while read -r c b _; do
  [[ -z ${c:-} || $c == \#* ]] && continue
  CON+=("$c"); BAM+=("$b")
done <<< "$SAMPLES"
N=${#CON[@]}
CONDS=(); for c in "${CON[@]+"${CON[@]}"}"; do [[ " ${CONDS[*]+"${CONDS[*]}"} " == *" $c "* ]] || CONDS+=("$c"); done
BR=$BINDETECT/bindetect_results.txt
if [[ -n ${COND_NAMES:-} ]]; then read -r -a CONDS <<< "$COND_NAMES"
elif [[ $N -eq 0 && -s $BR ]]; then   # conditions of an existing BINDetect run
  read -r -a CONDS <<< "$(head -1 "$BR" | tr '\t' '\n' | sed -n 's/_mean_score$//p' | tr '\n' ' ')"
fi
NETONLY=0; [[ $N -eq 0 && -s $BR ]] && NETONLY=1
if [[ $N -eq 0 && -n ${BINDETECT_SET:-} && ! -s $BR ]]; then
  die "BINDETECT=$BINDETECT has no bindetect_results.txt. Contents:
$(ls "$BINDETECT" 2>&1 | head -8 | sed 's/^/       /')"
fi
LAB=()
for ((i = 0; i < N; i++)); do
  k=0; for ((j = 0; j <= i; j++)); do [[ ${CON[j]} == "${CON[i]}" ]] && k=$((k + 1)); done
  LAB+=("${CON[i]}_R$k")
done
chroms() { samtools view -H "$1" | awk -F'\t' '$1 == "@SQ" { for (i = 2; i <= NF; i++) if ($i ~ /^SN:/) print substr($i, 4) }'; }
G=$OUT/ref/genome.txt      # main chromosomes + lengths, FASTA naming

if has_step 0; then
  echo "== 0. Inputs"
  if [[ -n ${ATACDIR:-} ]]; then
    echo "   BAM files under $ATACDIR (filtered_bam/ is usually the one to use):"
    find -L "$ATACDIR" -maxdepth 3 -name '*.bam' 2>/dev/null | sort | sed 's/^/      /' | head -60
    echo
  fi
  if [[ $NETONLY == 1 ]]; then
    echo "   no BAMs given: network only, from the existing BINDetect run $BINDETECT"
    echo "   conditions: ${CONDS[*]} ($(( $(wc -l < "$BR") - 1 )) motifs, $(ls -d "$BINDETECT"/*/beds 2>/dev/null | wc -l) with bound-site beds)"
    for c in "${CONDS[@]}"; do
      [[ -n $(ls "$BINDETECT"/*/beds/*_"${c}"_bound.bed 2>/dev/null | head -1) ]] || echo "   WARNING: no *_${c}_bound.bed files"
    done
  fi
  [[ $N -gt 0 || $NETONLY == 1 ]] || die "no samples. Give SAMPLES (condition BAM per line) or SAMPLES_FILE; see the top of this script.
       To list candidate BAMs: ATACDIR=/path/to/ATAC/analysis STEPS=0 bash tobias.sh"
  [[ $N -gt 0 ]] && printf '   %-12s %-10s %7s %10s %8s  %s\n' label condition size "reads(M)" "chr" path
  for ((i = 0; i < N; i++)); do
    b=${BAM[i]}
    [[ -s $b ]] || die "${LAB[i]}: $b not found"
    [[ -s $b.bai || -s ${b%.bam}.bai ]] || { echo "   indexing $b"; samtools index -@ "$THREADS" "$b"; }
    nr=$(samtools idxstats "$b" | awk '{ s += $3 } END { printf "%.1f", s / 1e6 }')
    st=$(chroms "$b" | awk '/^chr/ { c = 1 } END { print c ? "chr1" : "1" }')
    printf '   %-12s %-10s %7s %10s %8s  %s\n' "${LAB[i]}" "${CON[i]}" "$(du -hL "$b" | cut -f1)" "$nr" "$st" "$b"
  done
  [[ $NETONLY == 1 ]] || echo "   conditions: ${CONDS[*]}"
  [[ ${#CONDS[@]} -ge 1 ]] || die "no conditions"
  for f in "$GENOME" "$GTF" "$BLACKLIST"; do [[ -s $f ]] || die "$f not found (override GENOME= / GTF= / BLACKLIST=)"; done
  [[ -s $GENOME.fai ]] || samtools faidx "$GENOME"
  # chromosome names must agree between BAMs and FASTA
  [[ $N -gt 0 ]] && miss=$(comm -23 <(chroms "${BAM[0]}" | grep -E '^(chr)?([1-9]|1[0-9]|X|Y)$' | LC_ALL=C sort) <(cut -f1 "$GENOME.fai" | LC_ALL=C sort) | head -3 | tr '\n' ' ')
  [[ -z ${miss:-} ]] || die "main chromosomes of the BAM ($miss...) are not in $GENOME: different naming or genome version"
  echo "   genome: $GENOME"
  echo "   genes:  $GTF"
  [[ $NETONLY == 1 ]] || echo "   motifs: $MOTIFS $( [[ -s $MOTIFS ]] && echo '' || echo '(will be downloaded)')"
  echo "   expression filter: ${EXPR:-none (all TFs with a motif are kept; give EXPR= to filter, as in the paper)}"
  if [[ -n $EXPR ]]; then
    [[ -s $EXPR ]] || die "EXPR=$EXPR not found"
    hdr=$(head -1 "$EXPR" | tr '\t' ' ')
    for c in "${CONDS[@]}"; do [[ " $hdr " == *" $c "* ]] || echo "   WARNING: no column '$c' in $EXPR (header: $hdr); no filter for $c"; done
  fi
  [[ $NETONLY == 1 ]] || echo "   TOBIAS: $(command -v TOBIAS || echo 'NOT FOUND (needed from step 2)')"
  [[ $NETONLY == 1 ]] || echo "   MACS:   ${MACS:-NOT FOUND (needed for step 1)}"
fi
[[ $N -gt 0 || $NETONLY == 1 ]] || die "no samples (SAMPLES / SAMPLES_FILE)"
for st in 1 2 3 4; do has_step $st && [[ $N -eq 0 ]] && die "step $st needs BAMs (SAMPLES / SAMPLES_FILE); for the network only use STEPS=\"5 6\""; done
[[ -s $GENOME.fai ]] || samtools faidx "$GENOME"
awk -F'\t' -v OFS='\t' '$1 ~ /^(chr)?([1-9]|1[0-9]|X|Y)$/ { print $1, $2 }' "$GENOME.fai" | LC_ALL=C sort -k1,1 > "$G"
STYLE=$(awk 'NR == 1 { print ($1 ~ /^chr/) ? "chr" : "nochr" }' "$G")
restyle() {   # bed on stdin -> chromosome names as in the FASTA, main chromosomes only
  awk -F'\t' -v OFS='\t' -v G="$G" -v st="$STYLE" 'BEGIN { while ((getline l < G) > 0) { split(l, a, "\t"); ok[a[1]] = 1 } }
    /^(#|track|browser)/ { next } { if (st == "nochr") sub(/^chr/, "", $1); else if ($1 !~ /^chr/) $1 = "chr" $1; if ($1 in ok) print }'
}
BL=$OUT/ref/blacklist.bed
restyle < "$BLACKLIST" | cut -f1-3 | LC_ALL=C sort -k1,1 -k2,2n > "$BL"
PK=$OUT/peaks/union_peaks.bed

# ---------------------------------------------------------------------------------------------
if has_step 1; then
  echo "== 1. Peaks"
  [[ -n $MACS ]] || die "macs2/macs3 not found"
  for ((i = 0; i < N; i++)); do
    l=${LAB[i]}; np=$OUT/peaks/macs/${l}_peaks.broadPeak
    if [[ -s $np && ${FORCE:-0} != 1 ]]; then echo "   $l: peaks exist"; continue; fi
    "$MACS" callpeak -t "${BAM[i]}" -f BAM -g "$GSIZE" -n "$l" --outdir "$OUT/peaks/macs" \
      --nomodel --shift -100 --extsize 200 --broad --keep-dup all > "$OUT/peaks/macs/$l.log" 2>&1 \
      || die "MACS failed for $l, see $OUT/peaks/macs/$l.log"
    echo "   $l: $(wc -l < "$np") peaks"
  done
  for ((i = 0; i < N; i++)); do cat "$OUT/peaks/macs/${LAB[i]}_peaks.broadPeak"; done | cut -f1-3 | restyle \
    | LC_ALL=C sort -k1,1 -k2,2n | bedtools merge -i - | bedtools subtract -A -a - -b "$BL" > "$PK"
  echo "   union: $(wc -l < "$PK") peaks, $(awk '{ s += $3 - $2 } END { printf "%.1f", s / 1e6 }' "$PK") Mb -> $PK"
fi

# ---------------------------------------------------------------------------------------------
if has_step 2; then
  echo "== 2. Merge replicates + ATACorrect"
  need TOBIAS
  [[ -s $PK ]] || die "run step 1 first"
  for c in "${CONDS[@]}"; do
    m=$OUT/merged/$c.bam; bw=$OUT/atacorrect/${c}_corrected.bw
    if [[ -s $bw && ${FORCE:-0} != 1 ]]; then echo "   $c: corrected signal exists"; continue; fi
    bs=(); for ((i = 0; i < N; i++)); do [[ ${CON[i]} == "$c" ]] && bs+=("${BAM[i]}"); done
    if [[ ${#bs[@]} -eq 1 ]]; then ln -sf "${bs[0]}" "$m"
    else samtools merge -f -@ "$THREADS" -o "$m" "${bs[@]}"; fi
    [[ -s $m.bai ]] || samtools index -@ "$THREADS" "$m"
    echo "   $c: ${#bs[@]} BAM(s) -> ATACorrect"
    TOBIAS ATACorrect --bam "$m" --genome "$GENOME" --peaks "$PK" --blacklist "$BL" \
      --outdir "$OUT/atacorrect" --prefix "$c" --cores "$THREADS" > "$OUT/atacorrect/$c.log" 2>&1 \
      || die "ATACorrect failed for $c, see $OUT/atacorrect/$c.log"
  done
fi

# ---------------------------------------------------------------------------------------------
if has_step 3; then
  echo "== 3. Footprint scores"
  need TOBIAS
  for c in "${CONDS[@]}"; do
    fp=$OUT/footprints/${c}_footprints.bw
    if [[ -s $fp && ${FORCE:-0} != 1 ]]; then echo "   $c: footprints exist"; continue; fi
    TOBIAS FootprintScores --signal "$OUT/atacorrect/${c}_corrected.bw" --regions "$PK" \
      --output "$fp" --cores "$THREADS" > "$OUT/footprints/$c.log" 2>&1 \
      || die "FootprintScores failed for $c, see $OUT/footprints/$c.log"
    echo "   $c: $fp"
  done
fi

# ---------------------------------------------------------------------------------------------
if has_step 4; then
  echo "== 4. BINDetect"
  need TOBIAS
  if [[ ! -s $MOTIFS ]]; then
    echo "   downloading $MOTIFS_URL"
    { command -v wget >/dev/null && wget -q -O "$MOTIFS.part" "$MOTIFS_URL"; } \
      || { command -v curl >/dev/null && curl -sSfL -o "$MOTIFS.part" "$MOTIFS_URL"; } \
      || die "could not download the JASPAR motifs. Download $MOTIFS_URL elsewhere and copy it to $MOTIFS"
    grep -q '^>' "$MOTIFS.part" || die "downloaded motif file is not in JASPAR format"
    mv "$MOTIFS.part" "$MOTIFS"
  fi
  echo "   $(grep -c '^>' "$MOTIFS") motifs"
  sig=(); for c in "${CONDS[@]}"; do sig+=("$OUT/footprints/${c}_footprints.bw"); done
  TOBIAS BINDetect --motifs "$MOTIFS" --signals "${sig[@]}" --genome "$GENOME" --peaks "$PK" \
    --cond_names "${CONDS[@]}" --outdir "$BINDETECT" --cores "$THREADS" > "$OUT/bindetect.log" 2>&1 \
    || die "BINDetect failed, see $OUT/bindetect.log"
  echo "   $BR"
fi

# ---------------------------------------------------------------------------------------------
W=$OUT/ref/tss_windows.bed
TSS=$OUT/ref/tss.bed
if has_step 5; then
  if [[ $ASSIGN == window ]]; then echo "== 5. Bound sites in promoter windows (TSS -$UP / +$DOWN)"
  else echo "== 5. Bound sites -> nearest gene of their peak$( [[ $MAXDIST -gt 0 ]] && echo " (<= $MAXDIST bp)")"; fi
  [[ -s $BR ]] || die "$BR not found: run step 4 first, or point BINDETECT= to an existing BINDetect folder"
  python3 "$NP" windows --gtf "$GTF" --genome "$G" --up "$UP" --down "$DOWN" --out "$W" --tss "$TSS"
  echo "   $(wc -l < "$W") TSS windows"
  for c in "${CONDS[@]}"; do
    h=$OUT/network/hits_$c.tsv
    # every motif's bound sites in condition c: chr start end motif-folder
    sites=$OUT/tmp/sites_$c.bed
    # every motif's bound sites in condition c (main chromosomes): chr start end motif-folder peak
    for d in "$BINDETECT"/*/; do
      p=$(basename "$d"); f=$d/beds/${p}_${c}_bound.bed
      [[ -s $f ]] && awk -F'\t' -v OFS='\t' -v p="$p" -v G="$G" 'BEGIN { while ((getline l < G) > 0) { split(l, a, "\t"); ok[a[1]] = 1 } }
          ($1 in ok) { print $1, $2, $3, p, (NF >= 9 && $7 in ok ? $7 ":" $8 "-" $9 : $1 ":" $2 "-" $3) }' "$f"
    done > "$sites"
    read -r ns npk < <(awk -F'\t' '{ n++; pk[$5] = 1 } END { print n + 0, length(pk) }' "$sites")
    if [[ $ASSIGN == window ]]; then
      bedtools intersect -a "$sites" -b "$W" -wa -wb \
        | awk -F'\t' -v OFS='\t' '{ n[$4 "\t" $9]++ } END { for (k in n) print k, n[k] }' \
        | LC_ALL=C sort -k1,1 -k2,2 > "$h"
      nin=$(bedtools intersect -u -a "$sites" -b "$W" | wc -l)
      echo "   $c: $ns bound sites in $npk peaks; $nin sites in TSS windows ->" \
           "$(cut -f1 "$h" | sort -u | wc -l) motifs near $(cut -f2 "$h" | sort -u | wc -l) genes"
    else
      # peak centre -> nearest TSS (ties: first); every bound site of the peak -> that gene
      pg=$OUT/tables/peak_genes_$c.tsv
      { printf 'peak\tgene\tdistance_to_TSS\n'
        awk -F'\t' -v OFS='\t' '!seen[$5]++ { id = $5; c = id; sub(/:[^:]*$/, "", c); r = substr(id, length(c) + 2)
              split(r, b, "-"); m = int((b[1] + b[2]) / 2); print c, m, m + 1, id }' "$sites" \
          | LC_ALL=C sort -k1,1 -k2,2n \
          | bedtools closest -a - -b "$TSS" -d -t first \
          | awk -F'\t' -v OFS='\t' -v md="$MAXDIST" '$8 != "." && $NF >= 0 && (md == 0 || $NF <= md) { print $4, $8, $NF }'
      } > "$pg"
      awk -F'\t' -v OFS='\t' 'NR == FNR { if (FNR > 1) g[$1] = $2; next } ($5 in g) { n[$4 "\t" g[$5]]++ }
          END { for (k in n) print k, n[k] }' "$pg" "$sites" | LC_ALL=C sort -k1,1 -k2,2 > "$h"
      awk -F'\t' 'FNR > 1 { n++; d[n] = $3 } END { if (!n) { print "   (no peaks assigned)"; exit }
          asort_(d, n); printf "   peaks -> genes: %d peaks, median distance to TSS %.1f kb\n", n, d[int((n + 1) / 2)] / 1000 }
          function asort_(a, n,   i, j, t) { for (i = 2; i <= n; i++) { t = a[i]; for (j = i - 1; j > 0 && a[j] > t; j--) a[j + 1] = a[j]; a[j + 1] = t } }' "$pg"
      echo "   $c: $ns bound sites in $npk peaks -> $(cut -f1 "$h" | sort -u | wc -l) motifs," \
           "$(cut -f2 "$h" | sort -u | wc -l) genes ($pg)"
    fi
    rm -f "$sites"
  done
fi

# ---------------------------------------------------------------------------------------------
if has_step 6; then
  echo "== 6. Network tables and plots"
  PY=${PY:-python3}
  if ! "$PY" -c 'import matplotlib' 2>/dev/null; then   # TOBIAS's own python has matplotlib
    t=$(command -v TOBIAS || true)
    for q in ${t:+"$(dirname "$t")/python3"} ${t:+"$(dirname "$t")/python"}; do
      [[ -x $q ]] && "$q" -c 'import matplotlib, numpy' 2>/dev/null && { PY=$q; break; }
    done
  fi
  "$PY" -c 'import matplotlib' 2>/dev/null || die "no python with matplotlib. Activate an env that has it (e.g. the
       one you ran TOBIAS from: conda activate <env>), or give PY=/path/to/python, then rerun with STEPS=6"
  "$PY" "$NP" report --outdir "$OUT" --bindetect "$BINDETECT" --conds "${CONDS[@]}" --windows "$W" --top "$TOP" --targets "$TARGETS" \
    ${EXPR:+--expr "$EXPR" --expr-min "$EXPR_MIN"}
fi
