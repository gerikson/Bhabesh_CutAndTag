#!/usr/bin/env bash
# Repeat-element analysis of WT H4K16ac CUT&Tag: 2-cell vs Morula vs Blastocyst (+ IgG per stage).
#
# Why not the BAMs used so far: snakePipes filtered them with MAPQ >= 3, which removes most reads in
# young repeats (MERVL, IAP, L1Md, satellites). Here we start from the unfiltered Bowtie2 alignments
# (multi-mapping reads included; Bowtie2 places each at one of its best hits), so family-level
# counts are reliable. Single copies are not.
#
# Steps
#   0  find input BAMs and check they contain multi-mapping reads (run this first: STEPS=0)
#   1  RepeatMasker annotation, converted to the BAM chromosome names. Default: the repository GTF
#      /data/repository/organisms/GRCm38_ensembl/UCSC/mm10/rmsk.gtf (gene_id "family/class",
#      transcript_id = subfamily). A UCSC rmsk.txt(.gz) table also works (RMSK=...); if the file is
#      missing, the UCSC mm10 table is downloaded
#   2  per sample: properly paired fragments, duplicates removed (flag + coordinates), fragment
#      midpoint assigned to the repeat it falls in; counts per subfamily, all MAPQ and MAPQ >= 3
#   3  stage peak sets (wt_stages/peaksets/*_allreps.bed) overlapping repeats vs shuffled peaks
#   4  tables and plots (repeats.py)
#
#   STEPS=0 bash repeats.sh                 # check inputs only
#   bash repeats.sh                         # everything
#   BAMSRC=split bash repeats.sh            # use split_bam host BAMs (MAPQ >= 3 only) instead
#   FORCE=1 ...                             # recount samples that already have counts
#
# Output: $PROJ/repeats/{ref,counts,peaks,tables,plots}
set -euo pipefail

PROJ=/data/akhtar/group6/erikson_for_babesh/20261119_project4099_4100_4115_CaT_cpikein
OUT=${OUT:-$PROJ/repeats}
STEPS=${STEPS:-"0 1 2 3 4"}
THREADS=${THREADS:-8}
SORTMEM=${SORTMEM:-4G}
BAMSRC=${BAMSRC:-bowtie2}
NSHUF=${NSHUF:-5}
PEAKDIR=${PEAKDIR:-$PROJ/wt_stages/peaksets}
RMSK=${RMSK:-/data/repository/organisms/GRCm38_ensembl/UCSC/mm10/rmsk.gtf}
RMSK_URL=${RMSK_URL:-https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/rmsk.txt.gz}

SRC_2C=${SRC_2C:-$PROJ/2cell_mapping}
SRC_MO=${SRC_MO:-/data/akhtar/sequencing_data12/20261113_AV251009_2617661557_lanes_1_2/Analysis_4099_Tripathy_Akhtar/CUTandTag-seq_mm10_spike_dm6}
SRC_BL=${SRC_BL:-/data/akhtar/sequencing_data12/20261020_AV261103_2610515628_lanes_1_2/Analysis_4093_Tripathy_Akhtar/CUTandTag-seq_mm10_spike_dm6}

# label | stage | type | analysis folder | snakePipes sample name
SAMPLES=${SAMPLES:-"
2C_R1  2cell      H4K16ac $SRC_2C 2-cell_H4K16ac_Rep1
2C_R3  2cell      H4K16ac $SRC_2C 2-cell_H4K16ac_Rep3
MO_R1  Morula     H4K16ac $SRC_MO siSCR_Morula_H4K16ac_Rep1
MO_R3  Morula     H4K16ac $SRC_MO siSCR_Morula_H4K16ac_Rep3
MO_R4  Morula     H4K16ac $SRC_MO siSCR_Morula_H4K16ac_Rep4
BL_R1  Blastocyst H4K16ac $SRC_BL Blastocyst_H4K16ac_Rep1
BL_R2  Blastocyst H4K16ac $SRC_BL Blastocyst_H4K16ac_Rep2
BL_R3  Blastocyst H4K16ac $SRC_BL Blastocyst_H4K16ac_Rep3
2C_IgG 2cell      IgG     $SRC_2C 2-cell_IgG_Rep2
MO_IgG Morula     IgG     $SRC_MO siSCR_Morula_IgG_Rep1
BL_IgG Blastocyst IgG     $SRC_BL Blastocyst_IgG
"}

HERE=$(cd "$(dirname "$0")" && pwd)
RP=$HERE/repeats.py
die() { echo "ERROR: $*" >&2; exit 1; }
has_step() { [[ " $STEPS " == *" $1 "* ]]; }
# missing samtools / bedtools: try the cluster's environment modules (module load <tool>)
load_module() {
  if ! type module >/dev/null 2>&1; then
    for f in /etc/profile.d/modules.sh /etc/profile.d/lmod.sh /usr/share/lmod/lmod/init/bash \
             /usr/share/Modules/init/bash; do
      [[ -f $f ]] && { set +u; source "$f" >/dev/null 2>&1 || true; set -u; break; }
    done
  fi
  type module >/dev/null 2>&1 || return 0
  set +eu; module load "$1" >/dev/null 2>&1; set -eu
  command -v "$1" >/dev/null && echo "   (module load $1)"
  return 0
}
for t in samtools bedtools; do command -v $t >/dev/null || load_module $t; done
for t in samtools bedtools python3 awk sort; do
  command -v $t >/dev/null || die "$t not in PATH (and 'module load $t' did not provide it)"
done
mkdir -p "$OUT"/{ref,counts,peaks,tables,plots,tmp}

LAB=(); STG=(); TYP=(); SRC=(); NAM=()
while read -r l s t d n; do
  [[ -z ${l:-} ]] && continue
  LAB+=("$l"); STG+=("$s"); TYP+=("$t"); SRC+=("$d"); NAM+=("$n")
done <<< "$SAMPLES"
N=${#LAB[@]}

find_bam() {   # analysis folder, sample name -> path of the BAM to use (or nothing)
  local d=$1 n=$2 f
  if [[ $BAMSRC == split ]]; then
    f=$d/split_bam/${n}_host.bam; [[ -s $f ]] && echo "$f"; return 0
  fi
  for f in "$d/Bowtie2/$n.bam" "$d/Bowtie2/$n.markdup.bam" "$d/Bowtie2/$n.sorted.bam" "$d/Bowtie2/$n".*bam; do
    [[ -s $f && $f != *.bai ]] && { echo "$f"; return 0; }
  done
  return 0
}

# ---------------------------------------------------------------------------------------------
BAMS=()
for ((i = 0; i < N; i++)); do BAMS+=("$(find_bam "${SRC[i]}" "${NAM[i]}")"); done

if has_step 0; then
  echo "== 0. Input BAMs ($BAMSRC)"
  printf '%-7s %-11s %-7s %8s %10s %9s  %s\n' label stage type size "MAPQ<3" "dup flag" path
  missing=0
  for ((i = 0; i < N; i++)); do
    b=${BAMS[i]}
    if [[ -z $b ]]; then
      missing=1
      printf '%-7s %-11s %-7s %8s  NOT FOUND in %s\n' "${LAB[i]}" "${STG[i]}" "${TYP[i]}" - "${SRC[i]}/Bowtie2"
      continue
    fi
    sz=$(du -hL "$b" | cut -f1)
    # first 200k primary mapped reads: share with MAPQ < 3 (multi-mappers) and with the duplicate flag
    read -r lowq dupf < <( { samtools view -F 0x904 "$b" 2>/dev/null || true; } | head -200000 \
      | awk '{ n++; if ($5 < 3) q++; if (int($2 / 1024) % 2) d++ } END { if (n) printf "%.1f%% %.1f%%\n", 100*q/n, 100*d/n; else print "NA NA" }')
    printf '%-7s %-11s %-7s %8s %10s %9s  %s\n' "${LAB[i]}" "${STG[i]}" "${TYP[i]}" "$sz" "$lowq" "$dupf" "$b"
  done
  echo
  echo "MAPQ<3 should be well above 0% for Bowtie2 BAMs (multi-mappers kept). 'dup flag' > 0% means"
  echo "duplicates are marked; they are removed here in any case (by flag and by fragment coordinates)."
  if [[ $missing == 1 ]]; then
    echo
    echo "Some BAMs were not found. Contents of the Bowtie2 folders:"
    for d in $(printf '%s\n' "${SRC[@]}" | sort -u); do echo "-- $d/Bowtie2"; ls "$d/Bowtie2" 2>/dev/null | head -40; done
    echo "If the unfiltered BAMs are gone, rerun with BAMSRC=split (MAPQ>=3 only; repeats underestimated)."
  fi
fi
for ((i = 0; i < N; i++)); do
  if [[ -z ${BAMS[i]} ]] && { has_step 1 || has_step 2; }; then die "no BAM for ${LAB[i]} (see step 0)"; fi
done

# ---------------------------------------------------------------------------------------------
G=$OUT/ref/genome.txt
RB=$OUT/ref/rmsk.bed
if has_step 1; then
  echo "== 1. RepeatMasker annotation"
  if [[ ! -s $RMSK ]]; then
    echo "   $RMSK not found"
    RMSK=$OUT/ref/rmsk.mm10.txt.gz
  fi
  if [[ ! -s $RMSK ]]; then
    echo "   downloading $RMSK_URL"
    ok=0
    if command -v wget >/dev/null && wget -q -O "$RMSK.part" "$RMSK_URL"; then ok=1
    elif command -v curl >/dev/null && curl -sSfL -o "$RMSK.part" "$RMSK_URL"; then ok=1; fi
    if [[ $ok != 1 ]] || ! zcat -f "$RMSK.part" 2>/dev/null | head -1 | awk -F'\t' 'NF >= 16 { f = 1 } END { exit !f }'; then
      rm -f "$RMSK.part"
      die "could not download the RepeatMasker file (no internet or SSL error on this machine).
       Download it on another machine and copy it here:
         wget $RMSK_URL   (or open the link in a browser)
         scp rmsk.txt.gz <you>@<server>:$RMSK
       or point to an existing copy: RMSK=/path/rmsk.txt.gz bash repeats.sh"
    fi
    mv "$RMSK.part" "$RMSK"
  fi
  # main mouse chromosomes as named in the BAM (1..19, X, Y; with or without "chr")
  samtools view -H "${BAMS[0]}" | awk -F'\t' '$1 == "@SQ" { n = ""; l = ""
      for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) n = substr($i, 4); if ($i ~ /^LN:/) l = substr($i, 4) }
      if (n ~ /^(chr)?([1-9]|1[0-9]|X|Y)$/) print n "\t" l }' | LC_ALL=C sort -k1,1 > "$G"
  [[ $(wc -l < "$G") -ge 20 ]] || die "could not find the main mouse chromosomes in the BAM header"
  style=$(awk 'NR == 1 { print ($1 ~ /^chr/) ? "chr" : "nochr" }' "$G")
  # two input formats, detected from the first data line:
  #   GTF  (repository rmsk.gtf): 1 chr 4 start(1-based) 5 end 7 strand, gene_id "family/class",
  #        transcript_id "subfamily"
  #   UCSC rmsk table: 6 genoName 7 genoStart 8 genoEnd 10 strand 11 repName 12 repClass 13 repFamily
  fmt=$( { zcat -f "$RMSK" 2>/dev/null || true; } | awk -F'\t' '!/^#/ { print (NF >= 9 && $9 ~ /gene_id/) ? "gtf" : (NF >= 16 ? "ucsc" : "unknown"); exit }')
  [[ $fmt != unknown ]] || die "$RMSK is neither a RepeatMasker GTF nor a UCSC rmsk table"
  echo "   annotation: $RMSK ($fmt)"
  zcat -f "$RMSK" | awk -F'\t' -v OFS='\t' -v G="$G" -v st="$style" -v fmt="$fmt" '
      BEGIN { while ((getline l < G) > 0) { split(l, a, "\t"); ok[a[1]] = 1 } }
      /^#/ { next }
      { if (fmt == "gtf") {
          c = $1; s = $4 - 1; e = $5; str = $7
          g = $9; sub(/.*gene_id "/, "", g); sub(/".*/, "", g)
          n = $9; sub(/.*transcript_id "/, "", n); sub(/".*/, "", n)
          if (index(g, "/")) { fa = substr(g, 1, index(g, "/") - 1); cl = substr(g, index(g, "/") + 1) }
          else { fa = g; cl = g }
        } else {
          c = $6; s = $7; e = $8; str = $10; n = $11; cl = $12; fa = $13
        }
        if (st == "nochr") sub(/^chr/, "", c); else if (c !~ /^chr/) c = "chr" c
        if (!(c in ok)) next
        sub(/\?$/, "", cl); sub(/\?$/, "", fa)
        print c, s, e, n, cl, fa, str }' | LC_ALL=C sort -S "$SORTMEM" -k1,1 -k2,2n > "$RB"
  [[ -s $RB ]] || die "no repeats left after matching chromosome names to the BAM ($style)"
  awk -F'\t' '{ c[$5]++ } END { for (k in c) printf "      %-16s %9d\n", k, c[k] }' "$RB" | sort -k2,2nr | head -12
  echo "   $(wc -l < "$RB") repeats on $(wc -l < "$G") chromosomes ($style naming): $RB"
fi

# ---------------------------------------------------------------------------------------------
if has_step 2; then
  echo "== 2. Fragments in repeats"
  [[ -s $RB ]] || die "run step 1 first"
  for ((i = 0; i < N; i++)); do
    l=${LAB[i]}; c=$OUT/counts/$l.tsv; tot=$OUT/counts/$l.total
    if [[ -s $c && -s $tot && ${FORCE:-0} != 1 ]]; then echo "   $l: counts exist"; continue; fi
    echo "   $l: ${BAMS[i]}"
    mid=$OUT/tmp/$l.mid.bed
    # read 1 of properly paired, primary, mapped, non-duplicate pairs -> fragment, dedup on
    # coordinates, -> 1-bp midpoint with MAPQ and a fragment id
    { samtools view -@ "$THREADS" -f 0x42 -F 0xF0C "${BAMS[i]}" || true; } \
      | awk -F'\t' -v OFS='\t' -v G="$G" 'BEGIN { while ((getline l < G) > 0) { split(l, a, "\t"); ok[a[1]] = 1 } }
          ($3 in ok) && $9 != 0 { L = ($9 < 0) ? -$9 : $9; s = ($9 > 0) ? $4 - 1 : $8 - 1; print $3, s, s + L, $5 }' \
      | LC_ALL=C sort -S "$SORTMEM" -T "$OUT/tmp" -k1,1 -k2,2n -k3,3n -u \
      | awk -F'\t' -v OFS='\t' '{ m = $2 + int(($3 - $2) / 2); print $1, m, m + 1, $4, NR }' \
      | LC_ALL=C sort -S "$SORTMEM" -T "$OUT/tmp" -k1,1 -k2,2n > "$mid"
    awk -F'\t' '{ n++; if ($4 >= 3) u++ } END { print n + 0 "\t" u + 0 }' "$mid" > "$tot"
    # midpoint inside a repeat -> that repeat (first hit if annotations overlap)
    bedtools intersect -sorted -a "$mid" -b "$RB" -wa -wb \
      | awk -F'\t' -v OFS='\t' '$5 != last { last = $5; id = $9 "\t" $10 "\t" $11; a[id]++; if ($4 >= 3) u[id]++ }
          END { for (k in a) print k, a[k], u[k] + 0 }' | LC_ALL=C sort -k1,1 > "$c"
    rm -f "$mid"
    read -r na nu < "$tot"
    inrep=$(awk -F'\t' '{ s += $4 } END { print s + 0 }' "$c")
    awk -v l="$l" -v n="$na" -v u="$nu" -v r="$inrep" 'BEGIN {
      printf "      %s fragments (%.1f%% MAPQ>=3), %.1f%% of fragments in repeats\n", n, 100 * u / (n ? n : 1), 100 * r / (n ? n : 1) }'
  done
fi

# ---------------------------------------------------------------------------------------------
if has_step 3; then
  echo "== 3. Stage peaks overlapping repeats vs $NSHUF shuffles"
  [[ -s $RB ]] || die "run step 1 first"
  for st in 2cell Morula Blastocyst; do
    p=$PEAKDIR/${st}_allreps.bed
    [[ -s $p ]] || { echo "   $st: $p not found, skipped"; continue; }
    pk=$OUT/peaks/$st.peaks.bed
    awk -F'\t' -v OFS='\t' -v G="$G" 'BEGIN { while ((getline l < G) > 0) { split(l, a, "\t"); ok[a[1]] = 1 } }
        ($1 in ok) { print $1, $2, $3, $1 ":" $2 "-" $3 }' "$p" | LC_ALL=C sort -k1,1 -k2,2n -u > "$pk"
    bedtools intersect -sorted -a "$pk" -b "$RB" -wa -wb | cut -f4,8,9,10 > "$OUT/peaks/$st.obs.tsv"
    for ((k = 1; k <= NSHUF; k++)); do
      bedtools shuffle -i "$pk" -g "$G" -chrom -noOverlapping -seed "$k" | LC_ALL=C sort -k1,1 -k2,2n \
        | bedtools intersect -sorted -a - -b "$RB" -wa -wb \
        | awk -F'\t' -v OFS='\t' '{ print $1 ":" $2 "-" $3, $8, $9, $10 }' > "$OUT/peaks/$st.shuf$k.tsv"
    done
    echo "   $st: $(wc -l < "$pk") peaks"
  done
fi

# ---------------------------------------------------------------------------------------------
if has_step 4; then
  echo "== 4. Tables and plots"
  st=$OUT/tables/samples.tsv
  { printf 'label\tstage\ttype\tbam\n'
    for ((i = 0; i < N; i++)); do printf '%s\t%s\t%s\t%s\n' "${LAB[i]}" "${STG[i]}" "${TYP[i]}" "${BAMS[i]}"; done; } > "$st"
  python3 "$RP" "$OUT" "$NSHUF"
fi
