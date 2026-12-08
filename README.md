# Bhabesh_CutAndTag

H4K16ac CUT&Tag with a *Drosophila* (dm6) spike-in, mouse pre-implantation embryos.

## wt_stages.sh

Wild-type H4K16ac across 2-cell, Morula and Blastocyst.

- Spike-in factors: median of ratios on dm6 reads (50 kb bins, H4K16ac samples only), multiplied by
  the relative spike-in per cell from the sample sheet (1:1, 1:2, 1:10 nuclei : cells).
- Tracks: spike-in normalized (signal per cell) and CPM.
- Outputs (in `$OUT`, default `$PROJ/wt_stages`): `tables/`, `plots/`, `peaksets/`, `matrices/`.

Needs deepTools, samtools, bedtools and python3 with numpy. `kd_tools.py` must sit next to the script.

```bash
bash wt_stages.sh                 # all steps
STEPS="6" bash wt_stages.sh       # only some steps
PARSE_ONLY=1 bash wt_stages.sh    # print the sample table and spike-in amounts, then stop
```

Steps: 1 link inputs, 2 spike-in factors, 3 bigwigs, 4 peak sets, 5 heatmaps/profiles, 6 correlation/PCA
(spike-in and CPM).

## stage_union_heatmap.sh

All 8 samples over one peak set per stage (default: peaks in all replicates of the stage),
CPM and spike-in. Heatmap shows up to 5,000 random peaks per set (`MAXREG`); profiles use all peaks.
`MINREPS=1` gives the per-stage union instead.
