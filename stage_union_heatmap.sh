#!/usr/bin/env bash
# All 8 WT samples (replicates kept separate) over three region sets: the peak union of each stage
# (2-cell, Morula, Blastocyst). Needs wt_stages.sh steps 3 and 4 to have run (bigwigs, peaksets/).
#
#   bash stage_union_heatmap.sh                    # CPM, union = peak in >= 1 replicate of the stage
#   MINREPS=2 bash stage_union_heatmap.sh          # only peaks found in >= 2 replicates of the stage
#   NORM=spikein bash stage_union_heatmap.sh       # spike-in normalized tracks instead of CPM
#
# Note: with MINREPS=1 the Blastocyst union is ~890k regions, mostly from BL_R1 (19% of the genome called).
set -euo pipefail

PROJ=/data/akhtar/group6/erikson_for_babesh/20261119_project4099_4100_4115_CaT_cpikein
OUT=${OUT:-$PROJ/wt_stages}
NORM=${NORM:-cpm}          # cpm | spikein
MINREPS=${MINREPS:-1}
THREADS=${THREADS:-16}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
KD=$HERE/kd_tools.py

LAB=(2C_R1 2C_R3 MO_R1 MO_R3 MO_R4 BL_R1 BL_R2 BL_R3)
STAGES=(2cell Morula Blastocyst)

cd "$OUT"
mkdir -p peaksets matrices plots
BWS=(); for l in "${LAB[@]}"; do BWS+=("bw_$NORM/$l.bw"); [[ -s bw_$NORM/$l.bw ]] || { echo "missing bw_$NORM/$l.bw" >&2; exit 1; }; done

BEDS=(); NAMES=()
for st in "${STAGES[@]}"; do
  in=peaksets/${st}_merged_counts.bed
  [[ -s $in ]] || { echo "missing $in (run wt_stages.sh step 4)" >&2; exit 1; }
  b=peaksets/${st}_union_min${MINREPS}.bed
  awk -v m="$MINREPS" 'BEGIN{OFS="\t"} $4 >= m {print $1, $2, $3}' "$in" > "$b"
  n=$(wc -l < "$b")
  BEDS+=("$b"); NAMES+=("$st union (n=$n)")
  echo "$st: $n regions (peak in >= $MINREPS replicate(s))"
done

o=${NORM}_stage_unions_min${MINREPS}
computeMatrix reference-point --referencePoint center -R "${BEDS[@]}" -S "${BWS[@]}" --samplesLabel "${LAB[@]}" \
  -a 3000 -b 3000 --binSize 50 --missingDataAsZero --skipZeros -p "$THREADS" -o "matrices/$o.mat.gz"
z=$(python3 "$KD" zmax "matrices/$o.mat.gz")

plotHeatmap -m "matrices/$o.mat.gz" -o "plots/$o.heatmap.png" --colorMap Reds --zMin 0 --zMax "$z" \
  --sortUsing mean --refPointLabel 0 --regionsLabel "${NAMES[@]}" \
  --heatmapWidth 2.5 --heatmapHeight 18 --yAxisLabel "H4K16ac ($NORM)" \
  --plotTitle "WT H4K16ac ($NORM) over each stage's peak union"

# profiles: one panel per sample, one line per region set (same y-axis for all samples)
plotProfile -m "matrices/$o.mat.gz" -o "plots/$o.profile.png" --colors "#238b45" "#2171b5" "#d94801" \
  --refPointLabel 0 --regionsLabel "${NAMES[@]}" --yAxisLabel "H4K16ac ($NORM)" \
  --plotTitle "WT H4K16ac ($NORM) over each stage's peak union" --numPlotsPerRow 4

echo "Done: $OUT/plots/$o.heatmap.png and $o.profile.png"
