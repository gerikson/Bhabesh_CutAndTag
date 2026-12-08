#!/usr/bin/env python3
"""MultiQC-style duplication report from snakePipes Sambamba folders.

Reads every Sambamba/<sample>.markdup.txt (sambamba flagstat of the duplicate-MARKED bam, i.e.
before snakePipes removed duplicates with samtools view -F 1024) and, if a sample has no flagstat
file, falls back to the sambamba markdup log ("found N duplicates").

  python3 dup_report.py [SAMBAMBA_DIR ...] [--out PREFIX] [--include REGEX] [--exclude REGEX] [--wt]

--wt: only the 8 WT samples of wt_stages.sh (2-cell Rep1/3, siSCR Morula Rep1/3/4, Blastocyst
4093 Rep1-3), labelled 2C_R1 ... BL_R3 and grouped by stage; default --out .../duplication_WT.

Defaults: the three WT analysis folders (2-cell, Morula 4099, Blastocyst 4093) and
--out <project>/wt_stages/plots/duplication. Writes PREFIX.tsv, PREFIX.png (counts + %),
PREFIX.rate.png (duplication rate per sample) and prints a table.
Note: mouse and dm6 reads were marked together, so these rates cover host + spike-in.
"""
import argparse
import glob
import os
import re
import sys

PROJ = "/data/akhtar/group6/erikson_for_babesh/20261119_project4099_4100_4115_CaT_cpikein"
DEFAULT_DIRS = [
    PROJ + "/2cell_mapping/Sambamba",
    "/data/akhtar/sequencing_data12/20261113_AV251009_2617661557_lanes_1_2/Analysis_4099_Tripathy_Akhtar/"
    "CUTandTag-seq_mm10_spike_dm6/Sambamba",
    "/data/akhtar/sequencing_data12/20261020_AV261103_2610515628_lanes_1_2/Analysis_4093_Tripathy_Akhtar/"
    "CUTandTag-seq_mm10_spike_dm6/Sambamba",
]
# the 8 WT samples of wt_stages.sh: snakePipes name -> (label, stage), in plot order
WT = [("2-cell_H4K16ac_Rep1", "2C_R1", "2-cell"), ("2-cell_H4K16ac_Rep3", "2C_R3", "2-cell"),
      ("siSCR_Morula_H4K16ac_Rep1", "MO_R1", "Morula"), ("siSCR_Morula_H4K16ac_Rep3", "MO_R3", "Morula"),
      ("siSCR_Morula_H4K16ac_Rep4", "MO_R4", "Morula"),
      ("Blastocyst_H4K16ac_Rep1", "BL_R1", "Blastocyst"), ("Blastocyst_H4K16ac_Rep2", "BL_R2", "Blastocyst"),
      ("Blastocyst_H4K16ac_Rep3", "BL_R3", "Blastocyst")]
# MultiQC palette (Picard MarkDuplicates-like categories)
C_UNIQ, C_DUP, C_UNMAP = "#7cb5ec", "#f7a35c", "#c6c6c6"


def first_int(line):
    m = re.match(r"\s*(\d+)\s*\+\s*(\d+)", line)
    return int(m.group(1)) + int(m.group(2)) if m else None


def parse_flagstat(path):
    d = {}
    with open(path, errors="ignore") as fh:
        for line in fh:
            n = first_int(line)
            if n is None:
                continue
            if "in total" in line:
                d["total"] = n
            elif re.search(r"\bsecondary\b", line) and "secondary" not in d:
                d["secondary"] = n
            elif "supplementary" in line and "supplementary" not in d:
                d["supplementary"] = n
            elif re.search(r"\bduplicates\b", line) and "dup" not in d:
                d["dup"] = n
            elif re.search(r"\bmapped \(", line) and "mapped" not in d:
                d["mapped"] = n
            elif "paired in sequencing" in line:
                d["paired"] = n
    return d if {"total", "dup", "mapped"} <= d.keys() else None


def parse_markdup_log(path):
    """sambamba markdup stderr: 'sorted N end pairs' / 'and M single ends' / 'found K duplicates'."""
    txt = open(path, errors="ignore").read()
    pairs = re.search(r"sorted\s+(\d+)\s+end pairs", txt)
    singles = re.search(r"and\s+(\d+)\s+single ends", txt)
    dups = re.search(r"found\s+(\d+)\s+duplicates", txt)
    if not dups:
        return None
    reads = (2 * int(pairs.group(1)) if pairs else 0) + (int(singles.group(1)) if singles else 0)
    if reads == 0:
        return None
    return {"total": reads, "mapped": reads, "dup": int(dups.group(1)), "from_log": True}


def sample_of(path):
    b = os.path.basename(path)
    for suf in (".markdup.txt", ".markdup.log", ".flagstat.txt", ".txt", ".log"):
        if b.endswith(suf):
            return b[: -len(suf)]
    return b


def collect(dirs):
    rows = []
    for d in dirs:
        if not os.path.isdir(d):
            print("WARNING: not a folder, skipped: " + d, file=sys.stderr)
            continue
        m = re.search(r"Analysis_(\d+)", d)
        group = "2-cell (2cell_mapping)" if "2cell_mapping" in d else ("Analysis " + m.group(1) if m else
                                                                       os.path.basename(os.path.dirname(d.rstrip("/"))))
        found = {}
        for f in sorted(glob.glob(os.path.join(d, "*markdup*.txt")) + glob.glob(os.path.join(d, "*flagstat*.txt"))):
            r = parse_flagstat(f)
            if r:
                found.setdefault(sample_of(f), (r, f))
        for f in sorted(glob.glob(os.path.join(d, "**", "*markdup*.log"), recursive=True)
                        + glob.glob(os.path.join(d, "**", "*markdup*.err"), recursive=True)):
            s = re.sub(r"\.(markdup\.)?(log|err)$", "", os.path.basename(f)).replace(".markdup", "")
            if s not in found:
                r = parse_markdup_log(f)
                if r:
                    found[s] = (r, f)
        if not found:
            print("WARNING: no sambamba flagstat/markdup files recognised in " + d, file=sys.stderr)
            print("  files there: " + ", ".join(sorted(os.listdir(d))[:20]), file=sys.stderr)
        for s, (r, f) in sorted(found.items()):
            # primary mapped = mapped - secondary - supplementary (sambamba counts them in 'mapped')
            prim = r["mapped"] - r.get("secondary", 0) - r.get("supplementary", 0)
            prim_tot = r["total"] - r.get("secondary", 0) - r.get("supplementary", 0)
            rows.append({"group": group, "sample": s, "file": f, "total": prim_tot, "mapped": prim,
                         "dup": r["dup"], "unmapped": max(prim_tot - prim, 0),
                         "source": "markdup log" if r.get("from_log") else "flagstat"})
    return rows


def plot(rows, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    n = len(rows)
    names = [r["sample"] for r in rows]
    uniq = np.array([r["mapped"] - r["dup"] for r in rows], float)
    dup = np.array([r["dup"] for r in rows], float)
    unm = np.array([r["unmapped"] for r in rows], float)
    tot = uniq + dup + unm
    rate = 100 * dup / np.maximum(uniq + dup, 1)
    y = np.arange(n)[::-1]
    H = 0.38 * n + 2.0

    # group separators / labels
    bounds = [i for i in range(1, n) if rows[i]["group"] != rows[i - 1]["group"]]

    def deco(ax, labels=False):
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.grid(axis="x", color="#e6e6e6")
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0)
        for b in bounds:
            ax.axhline(y[b] + 0.5, color="#999999", lw=0.8, ls="--")

    # 1) counts + percentages (MultiQC "Picard: Mark Duplicates" style)
    fig, axs = plt.subplots(1, 2, figsize=(14, H), sharey=True, gridspec_kw={"width_ratios": [1.15, 1]})
    for ax, (a, b, c, xl) in zip(axs, [(uniq / 1e6, dup / 1e6, unm / 1e6, "Number of reads (millions)"),
                                       (100 * uniq / tot, 100 * dup / tot, 100 * unm / tot, "Percentage of reads")]):
        ax.barh(y, a, color=C_UNIQ, height=0.72, label="Unique mapped", edgecolor="white", lw=0.5)
        ax.barh(y, b, left=a, color=C_DUP, height=0.72, label="Duplicate", edgecolor="white", lw=0.5)
        ax.barh(y, c, left=a + b, color=C_UNMAP, height=0.72, label="Unmapped", edgecolor="white", lw=0.5)
        ax.set_xlabel(xl)
        deco(ax)
    axs[0].set_yticks(y)
    axs[0].set_yticklabels(names, fontsize=8)
    axs[0].set_xlim(0, tot.max() / 1e6 * 1.38)
    axs[1].set_xlim(0, 100)
    for yi, t, r, u in zip(y, tot, rate, uniq):
        axs[0].text(t / 1e6, yi, "  %.1f M, %.0f%% dup, %.1f M unique" % (t / 1e6, r, u / 1e6), va="center",
                    fontsize=7, color="#333333")
    for b in [0] + bounds:
        axs[1].text(100, y[b] + 0.45, rows[b]["group"] + " ", ha="right", va="bottom", fontsize=7, color="#555555")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, frameon=False)
    fig.suptitle(("WT H4K16ac: " if all(r.get("orig") for r in rows) else "") +
                 "Sambamba markdup: unique vs duplicate reads (before duplicate removal)", x=0.02, ha="left",
                 y=1 - 0.12 / H, va="top", fontsize=13)
    fig.text(0.02, 1 - 0.45 / H, "Mouse + dm6 spike-in reads together (marked before the host/spike-in split). "
             "Duplication rate = duplicates / mapped.", fontsize=8, color="#666666", va="top")
    fig.tight_layout(rect=(0, 0.55 / H, 1, 1 - 0.7 / H))
    fig.savefig(out + ".png", dpi=200)
    plt.close(fig)

    # 2) duplication rate per sample (MultiQC general-stats style bar, green -> red)
    fig, ax = plt.subplots(figsize=(8, H))
    cmap = matplotlib.colormaps["RdYlGn_r"] if hasattr(matplotlib, "colormaps") else plt.get_cmap("RdYlGn_r")
    ax.barh(y, rate, color=[cmap(r / 100) for r in rate], height=0.72, edgecolor="white", lw=0.5)
    for yi, r in zip(y, rate):
        ax.text(r, yi, " %.1f%%" % r, va="center", fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8)
    ax.set_xlim(0, 105)
    ax.set_xlabel("Duplication rate (% of mapped reads)")
    deco(ax)
    for b in [0] + bounds:
        ax.text(104, y[b] + 0.45, rows[b]["group"], ha="right", va="bottom", fontsize=7, color="#555555")
    ax.set_title("Duplication rate per sample", loc="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(out + ".rate.png", dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dirs", nargs="*", default=DEFAULT_DIRS)
    ap.add_argument("--out", default=None)
    ap.add_argument("--wt", action="store_true", help="only the 8 WT samples, short labels, grouped by stage")
    ap.add_argument("--include", default="", help="regex: keep only matching samples (e.g. 'H4K16ac')")
    ap.add_argument("--exclude", default="", help="regex: drop matching samples (e.g. 'IgG|siMOF')")
    a = ap.parse_args()

    rows = collect(a.dirs)
    if a.out is None:
        a.out = PROJ + "/wt_stages/plots/duplication" + ("_WT" if a.wt else "")
    if a.wt:
        by = {}
        for r in rows:          # Blastocyst_H4K16ac_RepN only from 4093 (4099 has siSCR_/siMOF_ Blastocysts)
            by.setdefault(r["sample"], r)
        sel = []
        for name, lab, st in WT:
            if name not in by:
                print("WARNING: WT sample not found: " + name, file=sys.stderr)
                continue
            r = dict(by[name]); r["orig"] = name; r["sample"] = lab; r["group"] = st
            sel.append(r)
        rows = sel
    if a.include:
        rows = [r for r in rows if re.search(a.include, r["sample"])]
    if a.exclude:
        rows = [r for r in rows if not re.search(a.exclude, r["sample"])]
    if not rows:
        sys.exit("ERROR: no samples found")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    with open(a.out + ".tsv", "w") as fh:
        fh.write("Group\tSample\tTotal reads\tMapped\tDuplicates\tUnique mapped\tUnmapped\tDuplication %\t"
                 "Unique mapped (M)\tSource\tFile\n")
        for r in rows:
            rate = 100 * r["dup"] / r["mapped"] if r["mapped"] else 0
            r["rate"] = rate
            fh.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f\t%s\t%s\n" % (
                r["group"], r["sample"], r["total"], r["mapped"], r["dup"], r["mapped"] - r["dup"],
                r["unmapped"], rate, (r["mapped"] - r["dup"]) / 1e6, r["source"], r["file"]))
    plot(rows, a.out)

    w = max(len(r["sample"]) for r in rows)
    print("%-*s %12s %12s %12s %8s" % (w, "Sample", "Mapped", "Duplicates", "Unique", "Dup %"))
    for r in rows:
        print("%-*s %12d %12d %12d %7.1f%%" % (w, r["sample"], r["mapped"], r["dup"], r["mapped"] - r["dup"], r["rate"]))
    print("\nWrote %s.tsv, %s.png, %s.rate.png" % (a.out, a.out, a.out))


if __name__ == "__main__":
    main()
