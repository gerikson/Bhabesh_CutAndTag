#!/usr/bin/env bash
# WT H4K16ac across development: 2-cell -> Morula -> Blastocyst (CUT&Tag, dm6 spike-in).
#   2-cell     : 2-cell_H4K16ac Rep1, Rep3          (projects 4115/4116, mapped with map_2cell.sh)
#   Morula     : siSCR_Morula_H4K16ac Rep1, 3, 4    (4099/4100; siSCR = control, no true WT morula)
#   Blastocyst : Blastocyst_H4K16ac Rep1-3          (4093, true WT)
# All Rep1s are kept. Spike-in factors are recomputed on all H4K16ac samples together.
#
# Needs deepTools, samtools, bedtools, python3 (numpy) and kd_tools.py next to this script.
#   bash wt_stages.sh                 # all steps
#   STEPS="5" bash wt_stages.sh       # only some steps
# Steps: 1 link inputs  2 spike-in table + factors  3 bigwigs  4 peak sets + peak table
#        5 heatmaps/profiles (TSS, union of stage peaks, each stage's peaks)  6 correlation/PCA
set -euo pipefail

PROJ=/data/akhtar/group6/erikson_for_babesh/20261119_project4099_4100_4115_CaT_cpikein
OUT=${OUT:-$PROJ/wt_stages}
SRC_2C=$PROJ/2cell_mapping
SRC_MO=/data/akhtar/sequencing_data12/20261113_AV251009_2617661557_lanes_1_2/Analysis_4099_Tripathy_Akhtar/CUTandTag-seq_mm10_spike_dm6
SRC_BL=/data/akhtar/sequencing_data12/20261020_AV261103_2610515628_lanes_1_2/Analysis_4093_Tripathy_Akhtar/CUTandTag-seq_mm10_spike_dm6
BLACKLIST=/data/repository/organisms/GRCm38_ensembl/DKFZ/GRCm38_General_readAttractingRegions.UseThisOne.bed
GTF=/data/repository/organisms/GRCm38_ensembl/gencode/m19/genes.gtf
THREADS=16
SF_BIN=50000      # bin size for the spike-in factors (large bins: some samples have only ~17k dm6 reads)
STEPS=${STEPS:-"1 2 3 4 5 6"}

# label | stage | analysis folder | snakePipes sample name | cells per embryo | spike-in ratio
# From Bhabesh's sample sheet (H4K16ac_CUTnTAG_sample_details_06.08.2026.xlsx): spike-in nuclei were
# added to all embryos of a category at a fixed ratio, then split into replicates, so the number
# of embryos per reaction cancels out. Ratios (Excel had stored them as clock times):
#   4093 WT blastocyst 1:10   4099 (Rep1) 1:10   4100 (Rep2-4; "4041" in the sheet) 1:2   4115/4116 2-cell 1:1
# Spike-in nuclei : cells (0.1, 0.5, 1), per cell (decided 07.12.2026); Rep1's ~5x lower dm6 fraction fits this.
# RATIO_PER=embryo: spike-in per cell = ratio / cells per embryo (2-cell 2, morula 16, blastocyst 32)
# RATIO_PER=cell:   the ratio is already per cell; the cells column is ignored
# RATIO_PER=none:   no correction (per-reaction comparison)
RATIO_PER=${RATIO_PER:-cell}
SAMPLES="
2C_R1 2cell      $SRC_2C 2-cell_H4K16ac_Rep1       2  1
2C_R3 2cell      $SRC_2C 2-cell_H4K16ac_Rep3       2  1
MO_R1 Morula     $SRC_MO siSCR_Morula_H4K16ac_Rep1 16 0.1
MO_R3 Morula     $SRC_MO siSCR_Morula_H4K16ac_Rep3 16 0.5
MO_R4 Morula     $SRC_MO siSCR_Morula_H4K16ac_Rep4 16 0.5
BL_R1 Blastocyst $SRC_BL Blastocyst_H4K16ac_Rep1   32 0.1
BL_R2 Blastocyst $SRC_BL Blastocyst_H4K16ac_Rep2   32 0.1
BL_R3 Blastocyst $SRC_BL Blastocyst_H4K16ac_Rep3   32 0.1
"
STAGES=(2cell Morula Blastocyst)
STAGE_COL=("#238b45" "#2171b5" "#d94801")                         # stage means
REP_COL_2cell=("#74c476" "#238b45" "#00441b")
REP_COL_Morula=("#6baed6" "#2171b5" "#08306b")
REP_COL_Blastocyst=("#fdae6b" "#e6550d" "#7f2704")

HERE=$(cd "$(dirname "$0")" && pwd)
KD=$HERE/kd_tools.py
die() { echo "ERROR: $*" >&2; exit 1; }  # (used by the parser below)
has_step() { [[ " $STEPS " == *" $1 "* ]]; }

# ---- parse the sample table into parallel arrays
LAB=(); STG=(); SRC=(); NAM=(); CELLS=(); SPIKE=()
while read -r l st d n c s; do
  [[ -z ${l:-} ]] && continue
  LAB+=("$l"); STG+=("$st"); SRC+=("$d"); NAM+=("$n"); CELLS+=("${c:-1}"); SPIKE+=("${s:-1}")
done <<< "$SAMPLES"
N=${#LAB[@]}
# spike-in per cell, relative (mean = 1)
case $RATIO_PER in
  embryo) ;;
  cell)   for ((i = 0; i < N; i++)); do CELLS[i]=1; done ;;
  none)   for ((i = 0; i < N; i++)); do CELLS[i]=1; SPIKE[i]=1; done ;;
  *)      die "RATIO_PER must be embryo, cell or none" ;;
esac
AMT=($(for ((i = 0; i < N; i++)); do echo "${SPIKE[i]} ${CELLS[i]}"; done \
       | awk '{r[NR] = $1 / $2; s += r[NR]} END {for (i = 1; i <= NR; i++) printf "%.4f\n", r[i] * NR / s}'))
idx_of_stage() { local i; for ((i = 0; i < N; i++)); do if [[ ${STG[i]} == "$1" ]]; then echo "$i"; fi; done; }

if [[ ${PARSE_ONLY:-0} == 1 ]]; then   # for testing the table
  for ((i = 0; i < N; i++)); do echo "${LAB[i]} ${STG[i]} ${NAM[i]} cells=${CELLS[i]} spike=${SPIKE[i]} spike-per-cell=${AMT[i]}"; done
  for st in "${STAGES[@]}"; do echo "$st: $(idx_of_stage "$st" | tr '\n' ' ')"; done
  exit 0
fi

for t in samtools bedtools bamCoverage computeMatrix plotHeatmap plotProfile multiBamSummary \
         multiBigwigSummary plotCorrelation plotPCA python3; do
  command -v "$t" >/dev/null || die "$t not on PATH (conda activate cutntag_kd)"
done
[[ -f $KD ]] || die "kd_tools.py not found next to this script"

mkdir -p "$OUT"/{bam,seacr,tables,bw_spikein,bw_cpm,peaksets,matrices,plots}
cd "$OUT"

# ---------------------------------------------------------------------------------------------
if has_step 1; then
  echo "== 1. Link BAMs and SEACR peaks"
  for ((i = 0; i < N; i++)); do
    for k in host spikein; do
      f=${SRC[i]}/split_bam/${NAM[i]}_$k.bam
      [[ -s $f ]] || die "$f not found"
      ln -sfn "$f" "bam/${LAB[i]}_$k.bam"
      if [[ -s $f.bai ]]; then ln -sfn "$f.bai" "bam/${LAB[i]}_$k.bam.bai"; else samtools index "bam/${LAB[i]}_$k.bam"; fi
    done
    f=${SRC[i]}/SEACR/${NAM[i]}_host.stringent.bed
    [[ -s $f ]] || die "$f not found"
    ln -sfn "$f" "seacr/${LAB[i]}.bed"
  done
  ls -l bam seacr | head -40
fi

# ---------------------------------------------------------------------------------------------
if has_step 2; then
  echo "== 2. Spike-in table and scaling factors"
  B=(); for ((i = 0; i < N; i++)); do B+=("bam/${LAB[i]}_spikein.bam"); done
  multiBamSummary bins -b "${B[@]}" --labels "${LAB[@]}" --binSize "$SF_BIN" -o tables/spikein.npz \
    --scalingFactors tables/spikein.factors.median_of_ratios.txt -p "$THREADS"
  HOST=(); SPK=()
  for ((i = 0; i < N; i++)); do
    HOST+=("$(samtools view -@ 8 -c -F 0x904 "bam/${LAB[i]}_host.bam")")
    SPK+=("$(samtools view -@ 8 -c -F 0x904 "bam/${LAB[i]}_spikein.bam")")
  done
  meanspk=$(printf '%s\n' "${SPK[@]}" | awk '{s += $1} END {print s / NR}')
  {
    printf 'Sample\tStage\tHost reads\tSpike-in reads\tSpike-in %%\tFactor (median of ratios)\tFactor (total spike-in)\tCells per embryo\tSpike-in ratio\tSpike-in per cell (rel.)\tFactor used\tNormalized host reads (M)\n'
    for ((i = 0; i < N; i++)); do
      mor=$(awk -v s="${LAB[i]}" 'NR > 1 && $1 == s {print $2}' tables/spikein.factors.median_of_ratios.txt)
      awk -v s="${LAB[i]}" -v st="${STG[i]}" -v h="${HOST[i]}" -v k="${SPK[i]}" -v m="$mor" -v ms="$meanspk" -v a="${AMT[i]}" -v c="${CELLS[i]}" -v sp="${SPIKE[i]}" 'BEGIN {
        f = m * a
        printf "%s\t%s\t%d\t%d\t%.2f\t%.3f\t%.3f\t%s\t%s\t%s\t%.3f\t%.3f\n", s, st, h, k, 100 * k / (h + k), m, ms / k, c, sp, a, f, h * f / 1e6 }'
    done
  } > tables/spikein_summary.tsv
  awk -F'\t' 'NR > 1 {print $1 "\t" $11}' tables/spikein_summary.tsv > tables/factors.used.txt
  column -t -s $'\t' tables/spikein_summary.tsv
  python3 "$KD" reads tables/spikein_summary.tsv plots/reads_mouse_vs_dm6.png "WT H4K16ac: mouse vs Drosophila spike-in reads"
fi

# ---------------------------------------------------------------------------------------------
if has_step 3; then
  echo "== 3. Bigwigs"
  [[ -s tables/factors.used.txt ]] || die "run step 2 first"
  for ((i = 0; i < N; i++)); do
    l=${LAB[i]}; f=$(awk -v s="$l" '$1 == s {print $2}' tables/factors.used.txt)
    [[ -s bw_spikein/$l.bw ]] || bamCoverage -b "bam/${l}_host.bam" -o "bw_spikein/$l.bw" --scaleFactor "$f" \
      --normalizeUsing None --binSize 10 --extendReads -p "$THREADS" --blackListFileName "$BLACKLIST"
    [[ -s bw_cpm/$l.bw ]] || bamCoverage -b "bam/${l}_host.bam" -o "bw_cpm/$l.bw" \
      --normalizeUsing CPM --binSize 10 --extendReads -p "$THREADS" --blackListFileName "$BLACKLIST"
  done
  if command -v bigwigAverage >/dev/null; then
    for st in "${STAGES[@]}"; do for d in bw_spikein bw_cpm; do
      B=(); for i in $(idx_of_stage "$st"); do B+=("$d/${LAB[i]}.bw"); done
      [[ -s $d/$st.mean.bw ]] || bigwigAverage -b "${B[@]}" -o "$d/$st.mean.bw" --binSize 10 -p "$THREADS"
    done; done
  fi
fi

# ---------------------------------------------------------------------------------------------
if has_step 4; then
  echo "== 4. Peak sets"
  for st in "${STAGES[@]}"; do
    I=($(idx_of_stage "$st")); n=${#I[@]}
    for j in "${!I[@]}"; do awk -v r="$j" 'BEGIN{OFS="\t"} {print $1, $2, $3, r}' "seacr/${LAB[${I[j]}]}.bed"; done \
      | sort -k1,1 -k2,2n | bedtools merge -i - -c 4 -o count_distinct \
      | bedtools intersect -v -a - -b "$BLACKLIST" > "peaksets/${st}_merged_counts.bed"
    awk -v n="$n" '$4 == n' "peaksets/${st}_merged_counts.bed" | cut -f1-3 > "peaksets/${st}_allreps.bed"
  done
  cat peaksets/*_allreps.bed | sort -k1,1 -k2,2n | bedtools merge -i - > peaksets/union_stages.bed

  # per-sample peaks vs depth (SEACR peak numbers follow depth: compare with care)
  {
    printf 'Sample\tStage\tHost reads (M)\tSEACR peaks\tMb covered\t%% genome\n'
    for ((i = 0; i < N; i++)); do
      h=$(awk -v s="${LAB[i]}" -F'\t' '$1 == s {print $3}' tables/spikein_summary.tsv 2>/dev/null || true)
      awk -v s="${LAB[i]}" -v st="${STG[i]}" -v h="${h:-0}" '{n++; b += $3 - $2}
        END {printf "%s\t%s\t%.2f\t%d\t%.1f\t%.2f\n", s, st, h / 1e6, n, b / 1e6, 100 * b / 2.7e9}' "seacr/${LAB[i]}.bed"
    done
  } > tables/peaks_per_sample.tsv
  # overlap between the stages' reproducible peak sets: % of row-stage peaks overlapping column-stage peaks
  {
    printf 'Stage\tPeaks (all reps)'; for b in "${STAGES[@]}"; do printf '\t%% in %s' "$b"; done; echo
    for a in "${STAGES[@]}"; do
      na=$(wc -l < "peaksets/${a}_allreps.bed"); printf '%s\t%d' "$a" "$na"
      for b in "${STAGES[@]}"; do
        o=$(bedtools intersect -u -a "peaksets/${a}_allreps.bed" -b "peaksets/${b}_allreps.bed" | wc -l)
        awk -v o="$o" -v n="$na" 'BEGIN {printf "\t%.1f", (n > 0) ? 100 * o / n : 0}'
      done; echo
    done
  } > tables/stage_peak_overlap.tsv
  column -t -s $'\t' tables/peaks_per_sample.tsv; echo; column -t -s $'\t' tables/stage_peak_overlap.tsv
  wc -l peaksets/*.bed
fi

# ---------------------------------------------------------------------------------------------
if has_step 5; then
  echo "== 5. Heatmaps and profiles"
  COL=(); declare -i c2=0 cm=0 cb=0
  for ((i = 0; i < N; i++)); do
    case ${STG[i]} in
      2cell)      COL+=("${REP_COL_2cell[c2]}"); c2+=1 ;;
      Morula)     COL+=("${REP_COL_Morula[cm]}"); cm+=1 ;;
      Blastocyst) COL+=("${REP_COL_Blastocyst[cb]}"); cb+=1 ;;
    esac
  done
  # mouse gene TSSs only (the GTF also holds the dm6 *_spikein genes), 1 bp, strand kept for orientation
  if [[ ! -s peaksets/TSS_mm10_genes.bed ]]; then
    awk -F'\t' -v OFS='\t' '$3 == "gene" && $1 !~ /_spikein$/ {
        id = $9; sub(/.*gene_id "/, "", id); sub(/".*/, "", id)
        p = ($7 == "-") ? $5 : $4
        print $1, p - 1, p, id, 0, $7 }' "$GTF" | LC_ALL=C sort -k1,1 -k2,2n -u > peaksets/TSS_mm10_genes.bed
  fi
  echo "TSS regions: $(wc -l < peaksets/TSS_mm10_genes.bed) mouse genes"
  REGIONS=(TSS union_stages "${STAGES[@]/%/_allreps}")
  for norm in spikein cpm; do
    D=bw_$norm; YL="H4K16ac ($norm)"
    BWS=(); for ((i = 0; i < N; i++)); do BWS+=("$D/${LAB[i]}.bw"); done
    MEANS=(); for st in "${STAGES[@]}"; do MEANS+=("$D/$st.mean.bw"); done
    for rg in "${REGIONS[@]}"; do
      if [[ $rg == TSS ]]; then
        RARGS=(--referencePoint TSS -R peaksets/TSS_mm10_genes.bed); RP=TSS; RL=genes; TT="all mouse gene TSSs"
      else
        RARGS=(--referencePoint center -R "peaksets/$rg.bed"); RP=0; RL=peaks; TT="$rg (n=$(wc -l < "peaksets/$rg.bed"))"
      fi
      o=${norm}_$rg
      computeMatrix reference-point "${RARGS[@]}" -S "${BWS[@]}" --samplesLabel "${LAB[@]}" \
        -a 3000 -b 3000 --binSize 50 --missingDataAsZero --skipZeros -p "$THREADS" -o "matrices/$o.mat.gz"
      python3 "$KD" flank "matrices/$o.mat.gz" "matrices/$o.flank.mat.gz" 10
      z=$(python3 "$KD" zmax "matrices/$o.mat.gz")
      plotHeatmap -m "matrices/$o.mat.gz" -o "plots/$o.heatmap.png" --colorMap Reds --zMin 0 --zMax "$z" \
        --sortUsing mean --refPointLabel "$RP" --regionsLabel "$RL" --legendLocation none \
        --heatmapWidth 3 --heatmapHeight 15 --yAxisLabel "$YL" --xAxisLabel "" --plotTitle "WT H4K16ac, $TT"
      for f in "" .flank; do
        plotProfile -m "matrices/$o$f.mat.gz" -o "plots/$o$f.profile.png" --perGroup --colors "${COL[@]}" \
          --refPointLabel "$RP" --regionsLabel "$RL" --yAxisLabel "$YL${f:+ minus flank}" --plotTitle "WT H4K16ac, $TT"
      done
      # one line per stage
      if [[ -s ${MEANS[0]} ]]; then
        computeMatrix reference-point "${RARGS[@]}" -S "${MEANS[@]}" --samplesLabel "${STAGES[@]}" \
          -a 3000 -b 3000 --binSize 50 --missingDataAsZero --skipZeros -p "$THREADS" -o "matrices/$o.mean.mat.gz"
        python3 "$KD" flank "matrices/$o.mean.mat.gz" "matrices/$o.mean.flank.mat.gz" 10
        z=$(python3 "$KD" zmax "matrices/$o.mean.mat.gz")
        plotHeatmap -m "matrices/$o.mean.mat.gz" -o "plots/$o.mean.heatmap.png" --colorMap Reds --zMin 0 --zMax "$z" \
          --sortUsing mean --refPointLabel "$RP" --regionsLabel "$RL" --legendLocation none \
          --heatmapWidth 3 --heatmapHeight 15 --yAxisLabel "$YL" --xAxisLabel "" --plotTitle "WT H4K16ac, $TT"
        for f in "" .flank; do
          plotProfile -m "matrices/$o.mean$f.mat.gz" -o "plots/$o.mean$f.profile.png" --perGroup --colors "${STAGE_COL[@]}" \
            --refPointLabel "$RP" --regionsLabel "$RL" --yAxisLabel "$YL${f:+ minus flank}" --plotTitle "WT H4K16ac, $TT"
        done
      fi
    done
  done
fi

# ---------------------------------------------------------------------------------------------
if has_step 6; then
  echo "== 6. Correlation and PCA"
  # spike-in (original names) and CPM; PCA on spike-in tracks is dominated by the global level,
  # CPM shows differences in where the signal sits
  # PCA: one colour per stage, one marker shape per replicate within the stage
  SHAPES=(o s '^' D v)
  COL6=(); MRK=(); declare -i k2=0 km=0 kb=0
  for ((i = 0; i < N; i++)); do
    case ${STG[i]} in
      2cell)      COL6+=("${STAGE_COL[0]}"); MRK+=("${SHAPES[k2]}"); k2+=1 ;;
      Morula)     COL6+=("${STAGE_COL[1]}"); MRK+=("${SHAPES[km]}"); km+=1 ;;
      Blastocyst) COL6+=("${STAGE_COL[2]}"); MRK+=("${SHAPES[kb]}"); kb+=1 ;;
    esac
  done
  for norm in spikein cpm; do
    sfx=$([[ $norm == spikein ]] && echo "" || echo "_cpm")
    BWS=(); for ((i = 0; i < N; i++)); do BWS+=("bw_$norm/${LAB[i]}.bw"); done
    npz=tables/genome_5kb$sfx.npz
    [[ -s $npz ]] || multiBigwigSummary bins -b "${BWS[@]}" -l "${LAB[@]}" --binSize 5000 -bl "$BLACKLIST" -o "$npz" -p "$THREADS"
    plotCorrelation -in "$npz" -c spearman -p heatmap --skipZeros --removeOutliers --plotNumbers \
      --colorMap viridis -o plots/correlation_spearman_5kb$sfx.png --outFileCorMatrix tables/correlation_spearman_5kb$sfx.tsv
    # samples as points, scree = eigenvalues + cumulative variance (plotPCA --transpose layout;
    # done in kd_tools.py because the env's plotPCA has no --transpose). NTOP most variable bins.
    python3 "$KD" pca "$npz" plots/pca_5kb$sfx.png tables/pca_5kb$sfx.tsv "PCA, 5 kb bins ($norm)" \
      "${PCA_NTOP:-1000}" "$(IFS=,; echo "${COL6[*]}")" "$(IFS=,; echo "${MRK[*]}")"
  done

  # PCA on the combined stage peaks (CPM): genome-wide 5 kb bins are dominated by empty bins in the
  # shallow libraries (PC1 follows depth). Here: union_stages peaks, only peaks with signal in every
  # sample, ~reads per million per peak, log2(x + 1), all peaks.
  BWS=(); for ((i = 0; i < N; i++)); do BWS+=("bw_cpm/${LAB[i]}.bw"); done
  tab=tables/union_stages_cpm.tab
  [[ -s $tab ]] || multiBigwigSummary BED-file -b "${BWS[@]}" -l "${LAB[@]}" --BED peaksets/union_stages.bed \
    -o tables/union_stages_cpm.npz --outRawCounts "$tab" -p "$THREADS"
  # PCA_PEAK_KEEP=all (default): only peaks with signal in every sample; any: all peaks with signal
  keep=${PCA_PEAK_KEEP:-all}; ks=$([[ $keep == all ]] && echo "" || echo "_any")
  python3 "$KD" pca "$tab" plots/pca_union_peaks_cpm$ks.png tables/pca_union_peaks_cpm$ks.tsv \
    "PCA, combined stage peaks (cpm, log2 RPM+1, signal in $keep)" "${PCA_PEAK_NTOP:-0}" \
    "$(IFS=,; echo "${COL6[*]}")" "$(IFS=,; echo "${MRK[*]}")" 1 "$keep"
  # correlation on the same values, drawn by deepTools plotCorrelation (same look as the 5 kb one)
  pnpz=tables/union_stages_cpm_log2$ks.npz
  python3 "$KD" tonpz "$tab" "$pnpz" 1 "$keep"
  for meth in pearson spearman; do
    plotCorrelation -in "$pnpz" -c "$meth" -p heatmap --plotNumbers --colorMap viridis \
      --plotTitle "$meth, combined stage peaks (log2 RPM+1, signal in $keep)" \
      -o plots/correlation_${meth}_union_peaks_cpm$ks.png \
      --outFileCorMatrix tables/correlation_${meth}_union_peaks_cpm$ks.tsv
  done
fi

echo "Done. Tables: $OUT/tables  Plots: $OUT/plots"
