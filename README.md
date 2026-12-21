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
CPM and spike-in, standard deepTools heatmap on all peaks (`MAXREG=5000` thins the rows).
`MINREPS=1` gives the per-stage union instead.

## Repeat elements (`repeats.sh`, `repeats.py`)

H4K16ac over repeat classes / families / subfamilies for the WT stages, with IgG per stage.
Uses the unfiltered snakePipes `Bowtie2/` BAMs (multi-mappers kept), removes duplicates, assigns
each fragment midpoint to a RepeatMasker repeat (default: the repository GRCm38 rmsk.gtf), and compares with the genome share
(log2 obs/exp) and with the stage's IgG. Also tests stage peaks against shuffled peaks.

    STEPS=0 bash repeats.sh     # check the input BAMs first
    bash repeats.sh             # output in $PROJ/repeats/{tables,plots}

## TF footprinting and TF network (`tobias.sh`, `tobias_network.py`)

TOBIAS on (uli)ATAC-seq, as in Bentsen et al. 2020 (Nat Commun 11:4267): MACS2 peaks
(union) → ATACorrect → FootprintScores → BINDetect (JASPAR 2024 vertebrates) → bound sites in
TSS −10 kb/+1 kb windows → TF→TF edges per condition (both TFs expressed, if `EXPR` is given).
Not for CUT&Tag BAMs.

    ATACDIR=/path/to/ATAC/analysis STEPS=0 bash tobias.sh       # list candidate BAMs
    SAMPLES_FILE=atac_samples.txt STEPS=0 bash tobias.sh        # lines: condition  BAM
    SAMPLES_FILE=atac_samples.txt EXPR=tpm.tsv bash tobias.sh   # everything
    BINDETECT=/path/footprints/BINDetect OUT=/path/out STEPS="5 6" bash tobias.sh   # network from an existing BINDetect run
    MODE=diff BINDETECT=/path/BINDetect/Morula OUT=/path/out STEPS="5 6" bash tobias.sh   # BINDetect on differential peaks:
                                    # peak -> nearest gene, TF -> any gene (tf_target_matrix_<cond>.png, target_genes.tsv)

Output in `$PROJ/tobias`: `tables/network_edges.tsv` (load into Cytoscape: source/target),
`network_nodes.tsv` (degree, footprint score, differential binding per TF),
`tf_targets_<cond>.tsv` (all bound TF→gene pairs), `plots/network_<cond>.png`, `network_hubs.png`,
`footprint_scores_variable.png`; TOBIAS's own volcano plots are in `bindetect/`.
