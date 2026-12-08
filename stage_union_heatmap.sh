#!/usr/bin/env bash
# All 8 WT samples (replicates kept separate) over three peak sets, one per stage (2-cell, Morula,
# Blastocyst). Makes a CPM and a spike-in version. Needs wt_stages.sh steps 3 and 4
# (bigwigs, peaksets/).
#
#   bash stage_union_heatmap.sh                 # peaks in ALL replicates of a stage (intersection)
#   MINREPS=1 bash stage_union_heatmap.sh       # peaks in >= 1 replicate (union); 2 = >= 2 replicates
#   MAXREG=5000 bash stage_union_heatmap.sh     # thin the heatmap to 5,000 random peaks per set
#                                               # (default 0: all peaks)
#   NORMS=cpm bash stage_union_heatmap.sh       # only one normalization
#   FORCE=1 bash stage_union_heatmap.sh         # recompute matrices (default: reuse, replot only)
#
# Profiles always use all peaks of each set; MAXREG only thins the heatmap rows.
set -euo pipefail

PROJ=/data/akhtar/group6/erikson_for_babesh/20261119_project4099_4100_4115_CaT_cpikein
OUT=${OUT:-$PROJ/wt_stages}
NORMS=${NORMS:-"cpm spikein"}
MINREPS=${MINREPS:-all}
MAXREG=${MAXREG:-0}
THREADS=${THREADS:-16}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
KD=$HERE/kd_tools.py

LAB=(2C_R1 2C_R3 MO_R1 MO_R3 MO_R4 BL_R1 BL_R2 BL_R3)
LCOL=("#74c476" "#238b45" "#6baed6" "#2171b5" "#08306b" "#fdae6b" "#e6550d" "#7f2704")
STAGES=(2cell Morula Blastocyst)
SNAME=(2cell Morula Blastocyst)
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
  NAMES+=("${SNAME[k]}")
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

  # all peaks of each set (reused if present; FORCE=1 to recompute)
  if [[ ${FORCE:-0} == 1 || ! -s matrices/$o.mat.gz ]]; then
    computeMatrix reference-point --referencePoint center -R "${BEDS[@]}" -S "${BWS[@]}" --samplesLabel "${LAB[@]}" \
      -a 3000 -b 3000 --binSize 50 --missingDataAsZero --skipZeros -p "$THREADS" -o "matrices/$o.mat.gz"
  else
    echo "   reusing matrices/$o.mat.gz"
  fi
  hm=matrices/$o.mat.gz
  if [[ "${SHOW[*]}" != "${BEDS[*]}" ]]; then       # MAXREG > 0: thinned rows for the heatmap only
    hm=matrices/$o.show.mat.gz
    computeMatrix reference-point --referencePoint center -R "${SHOW[@]}" -S "${BWS[@]}" --samplesLabel "${LAB[@]}" \
      -a 3000 -b 3000 --binSize 50 --missingDataAsZero --skipZeros -p "$THREADS" -o "$hm"
  fi

  # standard deepTools heatmap (profiles on top), one colour scale for all 8 samples
  z=$(python3 "$KD" zmax "$hm")
  plotHeatmap -m "$hm" -o "plots/$o.heatmap.png" --colorMap Reds --zMin 0 --zMax "$z" \
    --sortUsing mean --refPointLabel 0 --regionsLabel "${NAMES[@]}" \
    --heatmapWidth 2.5 --heatmapHeight 18 --yAxisLabel "$YL" --xAxisLabel "" \
    --plotTitle "WT H4K16ac ($NORM), $SETTXT"

  # profiles: one panel per peak set, one line per sample
  plotProfile -m "matrices/$o.mat.gz" -o "plots/$o.profile.png" --perGroup --colors "${LCOL[@]}" \
    --refPointLabel 0 --regionsLabel "${NAMES[@]}" --yAxisLabel "$YL" \
    --plotTitle "" --legendLocation upper-right --plotWidth 7 --plotHeight 5
  echo "== $NORM: plots/$o.heatmap.png, plots/$o.profile.png"
done
