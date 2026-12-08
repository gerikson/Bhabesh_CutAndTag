#!/usr/bin/env python3
"""Helpers for finish_H4K16ac_KD.sh (needs numpy + matplotlib, both in the deepTools env).

  kd_tools.py flank IN.mat.gz OUT.mat.gz [NBINS]
      computeMatrix file -> same file with, per region and sample, the mean of the outer NBINS
      bins on each side (default 10 = 500 bp at 50-bp bins) subtracted.
  kd_tools.py zmax IN.mat.gz [PERCENTILE]
      prints one colour-scale maximum for plotHeatmap (default 95th percentile of all values).
  kd_tools.py peaks SPIKE.tab CPM.tab OUTPREFIX [ANNOTATED.tsv]
      siMOF vs siSCR per peak, from multiBigwigSummary BED-file --outRawCounts tables.
      Sample labels must start with SCR / MOF. ANNOTATED.tsv = annotate_peaks.R output, used to
      split peaks into promoter (<=1 kb from a TSS), proximal (1-5 kb) and distal (>5 kb).
      Writes OUTPREFIX.per_peak.tsv, .summary.tsv, .replicates.tsv and .log2fc.png,
      .replicates.png, .scatter.png
  kd_tools.py pca IN OUT.png OUT.tsv [TITLE] [NTOP=1000] [COLORS] [MARKERS] [PSEUDO=0.01] [KEEP=any]
      PCA with samples as points (like plotPCA --transpose). IN = multiBigwigSummary .npz (bins),
      or a BED-file --outRawCounts .tab from CPM bigwigs (converted to ~reads per million per region).
      COLORS / MARKERS: comma-separated, one per sample. KEEP=all: only regions with signal in
      every sample. NTOP=0: all regions.
  kd_tools.py corr IN OUT.png OUT.tsv [TITLE] [METHOD=pearson] [PSEUDO=1] [KEEP=all]
      Clustered sample correlation heatmap on the same log2 values as `pca`.
  kd_tools.py tonpz IN OUT.npz [PSEUDO=1] [KEEP=all]
      The same log2 values as `pca`, saved as a .npz for deepTools plotCorrelation.
  kd_tools.py reads SUMMARY.tsv OUT.png [TITLE]
      MultiQC-style stacked bars of mouse vs Drosophila (spike-in) reads per sample, counts and
      percentages. SUMMARY = wt_stages.sh step 2 tables/spikein_summary.tsv (columns "Sample",
      "Host reads", "Spike-in reads"; "Spike-in ratio" is shown if present).
"""
import gzip
import json
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore", RuntimeWarning)


# ---------- computeMatrix files ----------
def read_matrix(path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline()
        meta = json.loads(header[1:])
        rows, vals = [], []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append(f[:6])
            vals.append([float(x) for x in f[6:]])
    return header, meta, rows, np.array(vals, dtype=float)


def fmt(x):
    return "nan" if np.isnan(x) else "%.5g" % x


def cmd_flank(inp, out, nbins=10):
    nbins = int(nbins)
    header, meta, rows, v = read_matrix(inp)
    b = meta["sample_boundaries"]
    if v.size:
        for i in range(len(b) - 1):
            blk = v[:, b[i]:b[i + 1]]
            k = max(1, min(nbins, blk.shape[1] // 2))
            fl = np.nanmean(np.hstack([blk[:, :k], blk[:, -k:]]), axis=1)
            v[:, b[i]:b[i + 1]] = blk - fl[:, None]
    with gzip.open(out, "wt") as fh:
        fh.write(header)
        for r, x in zip(rows, v):
            fh.write("\t".join(r + [fmt(y) for y in x]) + "\n")


def cmd_zmax(inp, pct=95):
    _, _, _, v = read_matrix(inp)
    z = float(np.nanpercentile(v, float(pct))) if v.size else 1.0
    print("%.4g" % (z if z > 0 else 1e-3))


# ---------- per-peak comparison ----------
CLASSES = ["promoter (<=1 kb)", "proximal (1-5 kb)", "distal (>5 kb)"]


def nochr(c):
    return c[3:] if c.startswith("chr") else c


def read_tab(path):
    with open(path) as fh:
        labels = [h.strip("#'\" ") for h in fh.readline().rstrip("\n").split("\t")[3:]]
        d = {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d[(f[0], int(f[1]), int(f[2]))] = [float(x) for x in f[3:]]
    return labels, d


def read_annot(path):
    out = {}
    with open(path) as fh:
        ix = {h: i for i, h in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            try:
                d = abs(float(f[ix["distanceToTSS"]]))
                key = (nochr(f[ix["seqnames"]]), int(float(f[ix["start"]])), int(float(f[ix["end"]])))
            except (ValueError, IndexError):
                continue
            out[key] = CLASSES[0] if d <= 1000 else (CLASSES[1] if d <= 5000 else CLASSES[2])
    return out


def cmd_peaks(spike, cpm, prefix, annot=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels, S = read_tab(spike)
    lc, C = read_tab(cpm)
    if labels != lc:
        sys.exit("sample labels differ between %s and %s" % (spike, cpm))
    scr = [i for i, l in enumerate(labels) if l.startswith("SCR")]
    mof = [i for i, l in enumerate(labels) if l.startswith("MOF")]
    if not scr or not mof:
        sys.exit("need labels starting with SCR and MOF, got %s" % labels)
    keys = sorted(k for k in S if k in C)
    w = np.array([k[2] - k[1] for k in keys], dtype=float)
    data = {"spike-in": np.nan_to_num(np.array([S[k] for k in keys], dtype=float)),
            "CPM": np.nan_to_num(np.array([C[k] for k in keys], dtype=float))}

    if annot:
        a = read_annot(annot)
        cls = np.array([a.get((nochr(k[0]), k[1], k[2]), "unannotated") for k in keys], dtype=object)
    else:
        cls = np.array(["all"] * len(keys), dtype=object)
    groups = ["all"] + [c for c in CLASSES if (cls == c).any()]

    res = {}
    for name, X in data.items():
        a = X[:, scr].mean(1)
        b = X[:, mof].mean(1)
        pos = a[a > 0]
        eps = 0.05 * float(np.median(pos)) if pos.size else 1e-3   # pseudocount: 5% of a typical peak
        res[name] = (a, b, np.log2((b + eps) / (a + eps)), eps)

    # per-peak table
    with open(prefix + ".per_peak.tsv", "w") as fh:
        cols = ["chr", "start", "end", "width", "class"] + ["spike_" + l for l in labels]
        for name in res:
            t = name.replace("-", "")
            cols += [t + "_siSCR_mean", t + "_siMOF_mean", t + "_log2FC_siMOF_vs_siSCR"]
        fh.write("\t".join(cols) + "\n")
        for i, k in enumerate(keys):
            row = [k[0], str(k[1]), str(k[2]), str(int(w[i])), cls[i]] + [fmt(x) for x in data["spike-in"][i]]
            for name in res:
                a, b, l, _ = res[name]
                row += [fmt(a[i]), fmt(b[i]), "%.3f" % l[i]]
            fh.write("\t".join(row) + "\n")

    # summary: per normalization and peak class
    lines = ["normalization\tpeaks\tn\tmedian log2FC (siMOF/siSCR)\t% down >2x\t% up >2x\tsiMOF/siSCR total signal in peaks"]
    for name in res:
        a, b, l, _ = res[name]
        for g in groups:
            m = np.ones(len(keys), bool) if g == "all" else (cls == g)
            n = int(m.sum())
            if n == 0:
                continue
            tot = (b[m] * w[m]).sum() / max((a[m] * w[m]).sum(), 1e-12)
            lines.append("%s\t%s\t%d\t%.3f\t%.1f\t%.1f\t%.3f" % (
                name, g, n, np.median(l[m]), 100 * (l[m] < -1).mean(), 100 * (l[m] > 1).mean(), tot))
    with open(prefix + ".summary.tsv", "w") as fh:
        fh.write("\n".join(lines) + "\n")

    # per-replicate total signal in peaks, relative to the siSCR mean (the replicate-level readout)
    rel = {}
    with open(prefix + ".replicates.tsv", "w") as fh:
        fh.write("sample\tspike-in signal in peaks\tspike-in rel. to siSCR\tCPM signal in peaks\tCPM rel. to siSCR\n")
        for name, X in data.items():
            tot = (X * w[:, None]).sum(0)
            rel[name] = tot / tot[scr].mean()
        tS = (data["spike-in"] * w[:, None]).sum(0)
        tC = (data["CPM"] * w[:, None]).sum(0)
        for i, l in enumerate(labels):
            fh.write("%s\t%.4g\t%.3f\t%.4g\t%.3f\n" % (l, tS[i], rel["spike-in"][i], tC[i], rel["CPM"][i]))

    title = prefix.split("/")[-1]

    # plot 1: log2FC distributions, spike-in vs CPM, per peak class
    fig, ax = plt.subplots(figsize=(1.6 + 1.3 * len(groups), 4))
    pos, vals, cols = [], [], []
    for j, g in enumerate(groups):
        m = np.ones(len(keys), bool) if g == "all" else (cls == g)
        for k, name in enumerate(res):
            pos.append(j * 3 + k)
            vals.append(res[name][2][m])
            cols.append("#b2182b" if name == "spike-in" else "#999999")
    bp = ax.boxplot(vals, positions=pos, widths=0.8, showfliers=False, patch_artist=True)
    for p, c in zip(bp["boxes"], cols):
        p.set_facecolor(c)
        p.set_alpha(0.8)
    for med in bp["medians"]:
        med.set_color("black")
    ax.axhline(0, color="black", lw=0.8, ls="--")
    ax.set_xticks([j * 3 + 0.5 for j in range(len(groups))])
    ax.set_xticklabels(["%s\n(n=%d)" % (g, (np.ones(len(keys), bool) if g == "all" else (cls == g)).sum())
                        for g in groups], fontsize=8)
    ax.set_ylabel("log2 siMOF / siSCR (per peak)")
    ax.set_title(title, fontsize=9)
    ax.legend([bp["boxes"][0], bp["boxes"][1]], list(res), fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(prefix + ".log2fc.png", dpi=200)
    plt.close(fig)

    # plot 2: per-replicate total signal in peaks, relative to siSCR
    fig, axes = plt.subplots(1, 2, figsize=(6, 3.5), sharey=True)
    for ax, name in zip(axes, res):
        r = rel[name]
        for x, idx, c in ((0, scr, "#2171b5"), (1, mof, "#cb181d")):
            ax.bar(x, r[idx].mean(), color=c, alpha=0.3, width=0.6)
            ax.scatter([x + d for d in np.linspace(-0.12, 0.12, len(idx))], r[idx], color=c, zorder=3)
            for d, i in zip(np.linspace(-0.12, 0.12, len(idx)), idx):
                ax.annotate(labels[i].split("_")[-1], (x + d, r[i]), fontsize=6, xytext=(3, 0), textcoords="offset points")
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["siSCR", "siMOF"])
        ax.set_title(name, fontsize=9)
        ax.axhline(1, color="black", lw=0.6, ls="--")
    axes[0].set_ylabel("H4K16ac signal in peaks\n(relative to siSCR mean)")
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(prefix + ".replicates.png", dpi=200)
    plt.close(fig)

    # plot 3: per-peak siSCR vs siMOF, spike-in
    a, b, _, eps = res["spike-in"]
    fig, ax = plt.subplots(figsize=(4.2, 4))
    x, y = np.log10(a + eps), np.log10(b + eps)
    hb = ax.hexbin(x, y, gridsize=60, bins="log", cmap="viridis", mincnt=1)
    lo, hi = min(x.min(), y.min()), max(x.max(), y.max())
    ax.plot([lo, hi], [lo, hi], color="red", lw=0.8)
    ax.set_xlabel("log10 siSCR (spike-in norm.)")
    ax.set_ylabel("log10 siMOF (spike-in norm.)")
    ax.set_title(title, fontsize=9)
    fig.colorbar(hb, ax=ax, label="peaks (log)")
    fig.tight_layout()
    fig.savefig(prefix + ".scatter.png", dpi=200)
    plt.close(fig)

    print("\n".join(lines))


# ---------- PCA of samples (like plotPCA --transpose) ----------
FRAG = 250.0  # approx. CUT&Tag fragment length, to turn summed CPM coverage into reads per million


def read_signal(path):
    """.npz (multiBigwigSummary) -> mean signal per bin.
    .tab (multiBigwigSummary BED-file --outRawCounts on CPM bigwigs) -> mean CPM coverage x
    region length / FRAG, i.e. ~reads per million in the region."""
    if path.endswith(".npz"):
        d = np.load(path, allow_pickle=True)
        return np.asarray(d["matrix"], dtype=float), [str(x) for x in d["labels"]]
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
    labels = [h.strip("'\"#") for h in head[3:]]
    t = np.genfromtxt(path, delimiter="\t", skip_header=1, usecols=range(1, len(head)))
    t = np.atleast_2d(t)
    length = (t[:, 1] - t[:, 0])[:, None]
    return t[:, 2:] * length / FRAG, labels


def cmd_pca(inp, out_png, out_tsv, title="PCA", ntop=1000, colors="", markers="",
            pseudo=0.01, keep="any"):
    """Samples as points. log2(x + PSEUDO), keep the NTOP most variable regions (0 = all),
    centre each region across samples, SVD. KEEP=any: drop regions that are 0 in all samples;
    KEEP=all: keep only regions with signal in every sample.
    Top: PC1 vs PC2; bottom: eigenvalues + cumulative."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    m, labels = read_signal(inp)
    m = m[np.all(np.isfinite(m), axis=1)]
    n0 = m.shape[0]
    m = m[np.all(m > 0, axis=1)] if keep == "all" else m[m.sum(axis=1) > 0]
    print("%d of %d regions kept (signal in %s sample(s))" % (m.shape[0], n0, keep))
    m = np.log2(m + float(pseudo))
    ntop = int(ntop)
    if 0 < ntop < m.shape[0]:
        m = m[np.argsort(m.var(axis=1))[::-1][:ntop]]
    x = (m - m.mean(axis=1, keepdims=True)).T              # samples x bins
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    pcs = u * s
    eig = s ** 2 / (x.shape[0] - 1)
    frac = eig / eig.sum()
    n = len(labels)
    cols = colors.split(",") if colors else ["C%d" % (i % 10) for i in range(n)]
    mrks = markers.split(",") if markers else ["o"] * n

    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(9, 10))
    for i, lab in enumerate(labels):
        ax.scatter(pcs[i, 0], pcs[i, 1], c=cols[i], marker=mrks[i], s=90, label=lab,
                   edgecolors="black", linewidths=0.4)
    ax.axhline(0, ls=":", c="k", lw=1)
    ax.axvline(0, ls=":", c="k", lw=1)
    ax.set_xlabel("PC1 (%.1f%% of var. explained)" % (100 * frac[0]))
    ax.set_ylabel("PC2 (%.1f%% of var. explained)" % (100 * frac[1]))
    ax.set_title(title)
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), frameon=True, fontsize=9)

    k = np.arange(1, len(eig) + 1)
    ax2.bar(k, eig, color="#1f77b4")
    ax2.set_xlabel("Principal Component")
    ax2.set_ylabel("Eigenvalue")
    ax2.set_xticks(k)
    ax2.set_title("Scree plot")
    ax3 = ax2.twinx()
    ax3.plot(k, np.cumsum(frac), "o-", c="red", mfc="white", mec="black")
    ax3.axhline(1, ls=":", c="k", lw=1)
    ax3.set_ylim(0, 1.05)
    ax3.set_ylabel("Cumulative variability")
    fig.tight_layout()
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)

    with open(out_tsv, "w") as fh:
        fh.write("Sample\t" + "\t".join("PC%d" % (i + 1) for i in range(len(eig))) + "\n")
        for i, lab in enumerate(labels):
            fh.write(lab + "\t" + "\t".join(fmt(v) for v in pcs[i]) + "\n")
        fh.write("Eigenvalue\t" + "\t".join(fmt(v) for v in eig) + "\n")
        fh.write("Fraction\t" + "\t".join(fmt(v) for v in frac) + "\n")
    print("PCA on %d bins; PC1 %.1f%%, PC2 %.1f%%" % (m.shape[0], 100 * frac[0], 100 * frac[1]))


def cmd_corr(inp, out_png, out_tsv, title="Correlation", method="pearson", pseudo=1, keep="all"):
    """Sample-sample correlation on the same values as `pca`: log2(x + PSEUDO), regions filtered
    by KEEP (any / all). METHOD: pearson (on the log values) or spearman. Clustered heatmap."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    m, labels = read_signal(inp)
    m = m[np.all(np.isfinite(m), axis=1)]
    n0 = m.shape[0]
    m = m[np.all(m > 0, axis=1)] if keep == "all" else m[m.sum(axis=1) > 0]
    m = np.log2(m + float(pseudo))
    if method == "spearman":
        m = np.argsort(np.argsort(m, axis=0), axis=0).astype(float)
    c = np.corrcoef(m.T)
    n = len(labels)

    order = list(range(n))
    fig = plt.figure(figsize=(9, 7.5))
    try:
        from scipy.cluster.hierarchy import dendrogram, linkage
        from scipy.spatial.distance import squareform
        z = linkage(squareform(1 - c, checks=False), "average")
        axd = fig.add_axes([0.02, 0.1, 0.13, 0.75])
        dn = dendrogram(z, orientation="left", no_labels=True, color_threshold=0,
                        link_color_func=lambda k: "darkred", ax=axd)
        axd.axis("off")
        order = dn["leaves"][::-1]          # top-to-bottom, matching the heatmap rows
    except ImportError:
        pass
    c2 = c[np.ix_(order, order)]
    lab2 = [labels[i] for i in order]
    ax = fig.add_axes([0.16, 0.1, 0.62, 0.75])
    lo = max(0.0, np.floor(c2[~np.eye(n, dtype=bool)].min() * 10) / 10)
    im = ax.imshow(c2, cmap="viridis", vmin=lo, vmax=1, aspect="auto")
    for i in range(n):
        for j in range(n):
            ax.text(j, i, "%.2f" % c2[i, j], ha="center", va="center", fontsize=9,
                    color="black" if c2[i, j] > lo + 0.6 * (1 - lo) else "white")
    ax.set_xticks(range(n)); ax.set_xticklabels(lab2, rotation=45, ha="right")
    ax.set_yticks(range(n)); ax.set_yticklabels(lab2)
    ax.yaxis.tick_right()
    ax.set_title("%s\n%s, %d of %d regions" % (title, method, m.shape[0], n0))
    cax = fig.add_axes([0.88, 0.1, 0.025, 0.75])
    fig.colorbar(im, cax=cax)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)

    with open(out_tsv, "w") as fh:
        fh.write("\t" + "\t".join(labels) + "\n")
        for i, lab in enumerate(labels):
            fh.write(lab + "\t" + "\t".join("%.4f" % v for v in c[i]) + "\n")
    print("%s correlation on %d of %d regions" % (method, m.shape[0], n0))


def cmd_tonpz(inp, out_npz, pseudo=1, keep="all"):
    """Same values as `pca` (log2(x + PSEUDO), regions filtered by KEEP) written as a
    multiBigwigSummary-style .npz, so deepTools plotCorrelation can draw it."""
    m, labels = read_signal(inp)
    m = m[np.all(np.isfinite(m), axis=1)]
    n0 = m.shape[0]
    m = m[np.all(m > 0, axis=1)] if keep == "all" else m[m.sum(axis=1) > 0]
    m = np.log2(m + float(pseudo))
    with open(out_npz, "wb") as fh:          # file handle: np.savez would otherwise append .npz
        np.savez_compressed(fh, matrix=m, labels=np.array(labels))
    print("%d of %d regions written to %s" % (m.shape[0], n0, out_npz))


def cmd_reads(inp, out_png, title="Mouse vs Drosophila reads"):
    import csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    with open(inp) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    names = [r["Sample"] for r in rows]
    host = np.array([float(r["Host reads"]) for r in rows])
    spk = np.array([float(r["Spike-in reads"]) for r in rows])
    ratio = []
    for r in rows:
        v = r.get("Spike-in ratio", "")
        try:
            ratio.append("1:%g" % round(1 / float(v), 2))
        except (ValueError, ZeroDivisionError):
            ratio.append("")
    tot = host + spk
    pct = 100 * spk / tot
    C_HOST, C_SPK = "#7cb5ec", "#f7a35c"          # MultiQC default palette
    y = np.arange(len(names))[::-1]                 # first sample on top
    fig, axs = plt.subplots(1, 2, figsize=(12, 0.45 * len(names) + 1.8), sharey=True,
                            gridspec_kw={"width_ratios": [1.15, 1]})
    panels = [(host / 1e6, spk / 1e6, "Number of reads (millions)"),
              (100 * host / tot, pct, "Percentage of reads")]
    for ax, (a, b, xl) in zip(axs, panels):
        ax.barh(y, a, color=C_HOST, height=0.7, label="Mouse (mm10)", edgecolor="white", linewidth=0.5)
        ax.barh(y, b, left=a, color=C_SPK, height=0.7, label="Drosophila (dm6 spike-in)",
                edgecolor="white", linewidth=0.5)
        ax.set_xlabel(xl)
        ax.grid(axis="x", color="#e6e6e6")
        ax.set_axisbelow(True)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axs[0].set_yticks(y)
    axs[0].set_yticklabels(names)
    for yi, h, k in zip(y, host, spk):
        axs[0].text((h + k) / 1e6, yi, "  %.2f M / %.0fk" % (h / 1e6, k / 1e3), va="center", fontsize=8,
                    color="#333333")
    axs[0].set_xlim(0, tot.max() / 1e6 * 1.32)
    axs[1].set_xlim(0, 100)
    for yi, p, rt in zip(y, pct, ratio):
        axs[1].text(99, yi, "dm6 %.1f%%%s" % (p, "  (" + rt + ")" if rt else ""), va="center", ha="right",
                    fontsize=8, color="black")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0))
    top = 1 - 0.75 / fig.get_figheight()
    fig.suptitle(title, x=0.02, y=1 - 0.12 / fig.get_figheight(), ha="left", va="top", fontsize=13)
    fig.text(0.02, 1 - 0.45 / fig.get_figheight(), "Left: mouse reads (M) / dm6 reads (thousands).  "
             "Right: dm6 share and stated spike-in ratio (nuclei : cells).", fontsize=8, color="#666666",
             ha="left", va="top")
    fig.tight_layout(rect=(0, 0.6 / fig.get_figheight(), 1, top))
    fig.savefig(out_png, dpi=200)
    print("wrote", out_png)
    for n, h_, k, p in zip(names, host, spk, pct):
        print("%-28s mouse %10d  dm6 %8d  dm6 %5.1f%%" % (n, h_, k, p))


if __name__ == "__main__":
    cmds = {"flank": cmd_flank, "zmax": cmd_zmax, "peaks": cmd_peaks, "pca": cmd_pca, "corr": cmd_corr,
            "tonpz": cmd_tonpz, "reads": cmd_reads}
    if len(sys.argv) < 3 or sys.argv[1] not in cmds:
        sys.exit(__doc__)
    cmds[sys.argv[1]](*sys.argv[2:])
