#!/usr/bin/env bash
# All 8 WT samples (replicates kept separate) over three peak sets, one per stage (2-cell, Morula,
# Blastocyst). Makes a CPM and a spike-in version. Needs wt_stages.sh steps 3 and 4
# (bigwigs, peaksets/).
#
#   bash stage_union_heatmap.sh                 # peaks in ALL replicates of a stage (intersection)
#   MINREPS=1 bash stage_union_heatmap.sh       # peaks in >= 1 replicate (union); 2 = >= 2 replicates
#   MAXREG=0 bash stage_union_heatmap.sh        # show every peak in the heatmap (default: up to
#                                               # 5,000 random peaks per set so blocks are comparable)
#   NORMS=cpm bash stage_union_heatmap.sh       # only one normalization
#
# Profiles always use all peaks of each set; MAXREG only thins the heatmap rows.
set -euo pipefail

PROJ=/data/akhtar/group6/erikson_for_babesh/20261119_project4099_4100_4115_CaT_cpikein
OUT=${OUT:-$PROJ/wt_stages}
NORMS=${NORMS:-"cpm spikein"}
MINREPS=${MINREPS:-all}
MAXREG=${MAXREG:-5000}
THREADS=${THREADS:-16}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
KD=$HERE/kd_tools.py

LAB=(2C_R1 2C_R3 MO_R1 MO_R3 MO_R4 BL_R1 BL_R2 BL_R3)
LCOL=("#74c476" "#238b45" "#6baed6" "#2171b5" "#08306b" "#fdae6b" "#e6550d" "#7f2704")
STAGES=(2cell Morula Blastocyst)
SNAME=(2-cell Morula Blastocyst)
NREP=(2 3 3)

cd "$OUT"
mkdir -p peaksets matrices plots

# ---- peak sets ------------------------------------------------------------------------------
BEDS=(); SHOW=(); NAMES=(); TAG=""
for k in "${!STAGES[@]}"; do
  st=${STAGES[k]}
  in=peaksets/${st}_merged_counts.bed
  [[ -s $in ]] || { echo "missing $in (run wt_stages.sh step 4)" >&2; exit 1; }
  m=$MINREPS; [[ $m == all ]] && m=${NREP[k]}
  b=peaksets/${st}_peaks_min${m}.bed
  awk -v m="$m" 'BEGIN{OFS="\t"} $4 >= m {print $1, $2, $3}' "$in" > "$b"
  n=$(wc -l < "$b")
  s=$b
  if (( MAXREG > 0 && n > MAXREG )); then        # fixed-seed random subset for the heatmap only
    s=peaksets/${st}_peaks_min${m}.show${MAXREG}.bed
    awk -v seed=42 -v k="$MAXREG" -v n="$n" 'BEGIN{srand(seed)} {if (rand() < k / (n - NR + 1)) {print; k--}}' \
      "$b" > "$s"
  fi
  BEDS+=("$b"); SHOW+=("$s")
  ns=$(wc -l < "$s")
  if (( ns < n )); then NAMES+=("${SNAME[k]} $(printf "%'d" "$ns")/$(printf "%'d" "$n")")
  else NAMES+=("${SNAME[k]} $(printf "%'d" "$n")"); fi
  echo "${SNAME[k]}: $n peaks (in >= $m of ${NREP[k]} replicates), $ns shown in heatmap"
done
SETTXT=$([[ $MINREPS == all ]] && echo "peaks in all replicates of each stage" || echo "peaks in >= $MINREPS replicate(s)")
TAG=$([[ $MINREPS == all ]] && echo "intersect" || echo "min$MINREPS")

for NORM in $NORMS; do
  BWS=(); for l in "${LAB[@]}"; do
    [[ -s bw_$NORM/$l.bw ]] || { echo "missing bw_$NORM/$l.bw" >&2; exit 1; }; BWS+=("bw_$NORM/$l.bw")
  done
  o=${NORM}_stage_peaks_$TAG
  YL="H4K16ac ($NORM)"

  # heatmap (thinned rows), one colour scale for all 8 samples
  computeMatrix reference-point --referencePoint center -R "${SHOW[@]}" -S "${BWS[@]}" --samplesLabel "${LAB[@]}" \
    -a 3000 -b 3000 --binSize 50 --missingDataAsZero --skipZeros -p "$THREADS" -o "matrices/$o.show.mat.gz"
  z=$(python3 "$KD" zmax "matrices/$o.show.mat.gz")
  plotHeatmap -m "matrices/$o.show.mat.gz" -o "plots/$o.heatmap.png" --colorMap Reds --zMin 0 --zMax "$z" \
    --whatToShow "heatmap and colorbar" --sortUsing mean --sortRegions descend \
    --refPointLabel 0 --xAxisLabel "" --regionsLabel "${NAMES[@]}" \
    --heatmapWidth 1.8 --heatmapHeight 10 \
    --plotTitle "WT H4K16ac ($NORM), $SETTXT" --legendLocation none

  # profiles from all peaks: one panel per peak set, one line per sample
  computeMatrix reference-point --referencePoint center -R "${BEDS[@]}" -S "${BWS[@]}" --samplesLabel "${LAB[@]}" \
    -a 3000 -b 3000 --binSize 50 --missingDataAsZero --skipZeros -p "$THREADS" -o "matrices/$o.mat.gz"
  plotProfile -m "matrices/$o.mat.gz" -o "plots/$o.profile.png" --perGroup --colors "${LCOL[@]}" \
    --refPointLabel 0 --regionsLabel "${NAMES[@]}" --yAxisLabel "$YL" \
    --plotTitle "WT H4K16ac ($NORM), $SETTXT" --legendLocation upper-right --plotWidth 7 --plotHeight 5
  echo "== $NORM: plots/$o.heatmap.png, plots/$o.profile.png"
done
