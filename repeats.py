#!/usr/bin/env python3
"""Tables and plots for repeats.sh (numpy + matplotlib only).

  python3 repeats.py OUTDIR [NSHUF]

Reads OUTDIR/tables/samples.tsv, ref/genome.txt, ref/rmsk.bed, counts/<label>.tsv + .total and
peaks/<stage>.{obs,shufK}.tsv. Writes:
  tables/repeats_{class,family,subfamily}.tsv   long format, one row per repeat x sample:
      fragments (all MAPQ / MAPQ>=3), CPM, fraction of fragments, genome fraction,
      log2 obs/exp (enrichment over the genome background), log2 vs the stage's IgG (H4K16ac only)
  tables/peaks_repeats_{class,family}.tsv      % of stage peaks overlapping each repeat vs shuffled
  plots/repeats_class_composition.png          share of fragments per repeat class (+ genome)
  plots/repeats_family_enrichment.png          log2 obs/exp, families x samples
  plots/repeats_subfamily_variable.png         the subfamilies that change most between stages
  plots/repeats_key_subfamilies.png            embryo-relevant repeats (MERVL, IAP, L1Md, satellites...)
  plots/repeats_vs_IgG.png                     log2 H4K16ac / IgG per stage for the key subfamilies
  plots/peaks_repeat_overlap.png               stage peaks in repeat families vs shuffled peaks
"""
import os
import sys
from collections import defaultdict

import numpy as np

STAGES = ["2cell", "Morula", "Blastocyst"]
STAGE_COL = {"2cell": "#238b45", "Morula": "#2171b5", "Blastocyst": "#d94801"}
REP_COL = {"2cell": ["#74c476", "#238b45", "#00441b"], "Morula": ["#6baed6", "#2171b5", "#08306b"],
           "Blastocyst": ["#fdae6b", "#e6550d", "#7f2704"]}
CLASS_ORDER = ["LTR", "LINE", "SINE", "DNA", "Satellite", "Simple_repeat", "Low_complexity"]
CLASS_COL = {"LTR": "#7cb5ec", "LINE": "#f7a35c", "SINE": "#90ed7d", "DNA": "#8085e9",
             "Satellite": "#f15c80", "Simple_repeat": "#e4d354", "Low_complexity": "#2b908f",
             "other repeat": "#b0b0b0", "no repeat": "#ececec"}
KEY = ["MT2_Mm", "MERVL-int", "MT2B", "MT2B1", "MT2B2", "MT2C_Mm", "ORR1A0", "ORR1A1",
       "IAPEz-int", "IAPLTR1_Mm", "IAPLTR1a_Mm", "RLTR10", "MMERGLN-int", "MMETn-int", "ETnERV-int",
       "L1Md_T", "L1Md_A", "L1Md_Gf", "L1Md_F", "L1Md_F2",
       "GSAT_MM", "SYNREP_MM", "B1_Mm", "B2_Mm1a", "B2_Mm2"]
PC = 0.5      # pseudocount (fragments)


def read_tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def plt_setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return matplotlib, plt


def clean(ax, grid="x"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    if grid:
        ax.grid(axis=grid, color="#e6e6e6")
        ax.set_axisbelow(True)


def main(out, nshuf=5):
    samples = read_tsv(os.path.join(out, "tables", "samples.tsv"))
    labels = [s["label"] for s in samples]
    stage = {s["label"]: s["stage"] for s in samples}
    typ = {s["label"]: s["type"] for s in samples}
    h4 = [l for l in labels if typ[l] != "IgG"]
    igg = {stage[l]: l for l in labels if typ[l] == "IgG"}

    # genome and repeat bp per subfamily / family / class
    gsize = sum(int(l.split("\t")[1]) for l in open(os.path.join(out, "ref", "genome.txt")) if l.strip())
    bp = {"class": defaultdict(int), "family": defaultdict(int), "subfamily": defaultdict(int)}
    meta = {}
    for l in open(os.path.join(out, "ref", "rmsk.bed")):
        c, s, e, name, cl, fa = l.rstrip("\n").split("\t")[:6]
        n = int(e) - int(s)
        bp["subfamily"][name] += n
        bp["family"][fa] += n
        bp["class"][cl] += n
        meta[name] = (cl, fa)
    fam_class = {}
    for name, (cl, fa) in meta.items():
        fam_class.setdefault(fa, cl)

    # counts
    tot, totu = {}, {}
    cnt = {lv: defaultdict(lambda: defaultdict(float)) for lv in bp}
    cntu = {lv: defaultdict(lambda: defaultdict(float)) for lv in bp}
    for l in labels:
        a, u = open(os.path.join(out, "counts", l + ".total")).read().split()
        tot[l], totu[l] = float(a), float(u)
        for line in open(os.path.join(out, "counts", l + ".tsv")):
            name, cl, fa, n, nu = line.rstrip("\n").split("\t")
            for lv, key in (("subfamily", name), ("family", fa), ("class", cl)):
                cnt[lv][key][l] += float(n)
                cntu[lv][key][l] += float(nu)

    def stats(lv, key, l):
        n = cnt[lv][key][l]
        frac = n / tot[l]
        exp = bp[lv][key] / gsize
        oe = np.log2((n + PC) / (exp * tot[l] + PC))
        cpm = 1e6 * n / tot[l]
        vs = ""
        if typ[l] != "IgG" and stage[l] in igg:
            g = igg[stage[l]]
            vs = np.log2((cpm + 1) / (1e6 * cnt[lv][key][g] / tot[g] + 1))
        return n, frac, exp, oe, cpm, vs

    for lv in ("class", "family", "subfamily"):
        with open(os.path.join(out, "tables", "repeats_%s.tsv" % lv), "w") as fh:
            fh.write("level\trepeat\tclass\tfamily\tsample\tstage\ttype\tfragments\tfragments MAPQ>=3\t"
                     "CPM\tfraction of fragments\tgenome fraction\tlog2 obs/exp\tlog2 vs IgG\n")
            for key in sorted(bp[lv]):
                cl, fa = (meta[key] if lv == "subfamily" else ((fam_class.get(key, ""), key) if lv == "family"
                                                                 else (key, "")))
                for l in labels:
                    n, frac, exp, oe, cpm, vs = stats(lv, key, l)
                    fh.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%.3f\t%.3g\t%.3g\t%.3f\t%s\n" % (
                        lv, key, cl, fa, l, stage[l], typ[l], n, cntu[lv][key][l], cpm, frac, exp, oe,
                        "" if vs == "" else "%.3f" % vs))

    with open(os.path.join(out, "tables", "repeats_summary.tsv"), "w") as fh:
        fh.write("sample\tstage\ttype\tfragments\t% MAPQ>=3\t% in repeats\t% in repeats (MAPQ>=3 only)\n")
        for l in labels:
            r = sum(cnt["class"][k][l] for k in cnt["class"])
            ru = sum(cntu["class"][k][l] for k in cntu["class"])
            fh.write("%s\t%s\t%s\t%d\t%.1f\t%.1f\t%.1f\n" % (l, stage[l], typ[l], tot[l], 100 * totu[l] / tot[l],
                                                             100 * r / tot[l], 100 * ru / max(totu[l], 1)))

    matplotlib, plt = plt_setup()
    pdir = os.path.join(out, "plots")
    cols = h4 + [igg[s] for s in STAGES if s in igg]

    def collab(l):
        return l

    # 1) class composition (MultiQC-like stacked bars) -------------------------------------------
    classes = [c for c in CLASS_ORDER if c in bp["class"]]
    rows = ["Genome"] + cols
    fig, ax = plt.subplots(figsize=(10, 0.42 * len(rows) + 1.8))
    y = np.arange(len(rows))[::-1]
    left = np.zeros(len(rows))
    for c in classes + ["other repeat", "no repeat"]:
        v = []
        for r in rows:
            if r == "Genome":
                if c == "other repeat":
                    x = sum(bp["class"][k] for k in bp["class"] if k not in classes) / gsize
                elif c == "no repeat":
                    x = 1 - sum(bp["class"].values()) / gsize
                else:
                    x = bp["class"][c] / gsize
            else:
                if c == "other repeat":
                    x = sum(cnt["class"][k][r] for k in cnt["class"] if k not in classes) / tot[r]
                elif c == "no repeat":
                    x = 1 - sum(cnt["class"][k][r] for k in cnt["class"]) / tot[r]
                else:
                    x = cnt["class"][c][r] / tot[r]
            v.append(100 * x)
        v = np.array(v)
        ax.barh(y, v, left=left, color=CLASS_COL[c], height=0.72, label=c, edgecolor="white", lw=0.5)
        left += v
    ax.set_yticks(y)
    ax.set_yticklabels(rows)
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of fragments (genome: % of bp)")
    clean(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12 - 0.3 / len(rows)), ncol=5, frameon=False, fontsize=8)
    ax.set_title("Fragments by repeat class (midpoint in repeat; all MAPQ, deduplicated)", loc="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(pdir, "repeats_class_composition.png"), dpi=200)
    plt.close(fig)

    def heat(lv, keys, fname, title, value="oe", vmax=2.0, rowlab=None):
        m = np.array([[stats(lv, k, l)[3] if value == "oe" else stats(lv, k, l)[5] for l in cols] for k in keys], float)
        fig, ax = plt.subplots(figsize=(1.0 + 0.62 * len(cols) + 2.2, 0.3 * len(keys) + 2.2))
        im = ax.imshow(m, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(len(keys)))
        ax.set_yticklabels(rowlab or keys, fontsize=8)
        for i in range(len(keys)):
            for j in range(len(cols)):
                if np.isfinite(m[i, j]):
                    ax.text(j, i, "%.1f" % m[i, j], ha="center", va="center", fontsize=6.5,
                            color="white" if abs(m[i, j]) > vmax * 0.6 else "black")
        for j, l in enumerate(cols):            # stage colour strip on top
            ax.add_patch(matplotlib.patches.Rectangle((j - 0.5, -1.1), 1, 0.45, color=STAGE_COL[stage[l]],
                                                      alpha=0.45 if typ[l] == "IgG" else 1, clip_on=False))
        if igg and len(h4) < len(cols):
            ax.axvline(len(h4) - 0.5, color="black", lw=1)
        ax.set_ylim(len(keys) - 0.5, -1.2)
        cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        cb.set_label("log2 obs/exp" if value == "oe" else "log2 H4K16ac / IgG", fontsize=8)
        ax.set_title(title, loc="left", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(pdir, fname), dpi=200)
        plt.close(fig)

    # 2) families: enough sequence to be meaningful, ordered by class then genome share ----------
    fams = [f for f in bp["family"] if bp["family"][f] / gsize >= 5e-4 and fam_class.get(f) in CLASS_ORDER]
    fams.sort(key=lambda f: (CLASS_ORDER.index(fam_class[f]), -bp["family"][f]))
    heat("family", fams, "repeats_family_enrichment.png",
         "H4K16ac fragments per repeat family vs genome background (log2 obs/exp; IgG on the right)",
         rowlab=["%s (%s)" % (f, fam_class[f]) for f in fams])

    # 3) subfamilies changing most between stages (H4K16ac only), enough expected fragments ------
    minexp = min(tot[l] for l in h4)
    cand = [k for k in bp["subfamily"] if bp["subfamily"][k] / gsize * minexp >= 20
            and meta[k][0] not in ("Simple_repeat", "Low_complexity")]
    if cand:
        sm = {}
        for k in cand:
            per = [np.mean([stats("subfamily", k, l)[3] for l in h4 if stage[l] == s]) for s in STAGES
                   if any(stage[l] == s for l in h4)]
            sm[k] = per
        top = sorted(cand, key=lambda k: -(max(sm[k]) - min(sm[k])))[:40]
        top.sort(key=lambda k: (int(np.argmax(sm[k])), -max(sm[k])))
        heat("subfamily", top, "repeats_subfamily_variable.png",
             "Repeat subfamilies with the largest stage differences (log2 obs/exp per sample; top 40)",
             rowlab=["%s (%s)" % (k, meta[k][1]) for k in top])

    # 4) key embryo repeats: dot plot of log2 obs/exp per sample ---------------------------------
    keys = [k for k in KEY if k in bp["subfamily"]]
    if keys:
        fig, ax = plt.subplots(figsize=(max(8, 0.55 * len(keys) + 2), 4.8))
        xs = np.arange(len(keys))
        offs = {s: o for s, o in zip(STAGES, (-0.22, 0, 0.22))}
        for s in STAGES:
            reps = [l for l in h4 if stage[l] == s]
            for r_i, l in enumerate(reps):
                v = [stats("subfamily", k, l)[3] for k in keys]
                ax.scatter(xs + offs[s] + (r_i - (len(reps) - 1) / 2) * 0.05, v, s=18,
                           color=REP_COL[s][min(r_i, 2)], label=l, zorder=3, edgecolor="white", lw=0.3)
            if s in igg:
                v = [stats("subfamily", k, igg[s])[3] for k in keys]
                ax.scatter(xs + offs[s], v, s=22, marker="x", color="#888888",
                           label="IgG" if s == STAGES[0] else None, zorder=2)
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xticks(xs)
        ax.set_xticklabels(keys, rotation=45, ha="right", fontsize=8)
        ax.set_ylabel("log2 obs/exp (fragments vs genome share)")
        clean(ax, "y")
        ax.legend(fontsize=7, ncol=2, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        ax.set_title("Embryo-relevant repeats: H4K16ac enrichment per sample (grey x = IgG of the stage)",
                     loc="left", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(pdir, "repeats_key_subfamilies.png"), dpi=200)
        plt.close(fig)

        # 5) vs IgG, stage means
        if igg:
            fig, ax = plt.subplots(figsize=(max(8, 0.55 * len(keys) + 2), 4.2))
            w = 0.26
            for i_s, s in enumerate([s for s in STAGES if s in igg]):
                reps = [l for l in h4 if stage[l] == s]
                vals = np.array([[stats("subfamily", k, l)[5] for l in reps] for k in keys], float)
                ax.bar(xs + (i_s - 1) * w, vals.mean(1), width=w, color=STAGE_COL[s], label=s)
                for r_i in range(vals.shape[1]):
                    ax.scatter(xs + (i_s - 1) * w, vals[:, r_i], s=8, color="black", zorder=3)
            ax.axhline(0, color="black", lw=0.8)
            ax.set_xticks(xs)
            ax.set_xticklabels(keys, rotation=45, ha="right", fontsize=8)
            ax.set_ylabel("log2 (H4K16ac CPM + 1) / (IgG CPM + 1)")
            clean(ax, "y")
            ax.legend(frameon=False, fontsize=8)
            ax.set_title("Embryo-relevant repeats: H4K16ac over the stage's IgG (bars = mean, dots = replicates)",
                         loc="left", fontsize=10)
            fig.tight_layout()
            fig.savefig(os.path.join(pdir, "repeats_vs_IgG.png"), dpi=200)
            plt.close(fig)

    # 6) peaks overlapping repeats vs shuffled -----------------------------------------------------
    pk = {}
    for s in STAGES:
        pf = os.path.join(out, "peaks", s + ".peaks.bed")
        if not os.path.exists(pf):
            continue
        npk = sum(1 for _ in open(pf))

        def frac(path, col):
            hit = defaultdict(set)
            for line in open(path):
                p, name, cl, fa = line.rstrip("\n").split("\t")
                hit[{"class": cl, "family": fa}[col]].add(p)
            return {k: len(v) / npk for k, v in hit.items()}
        pk[s] = {"n": npk}
        for lv in ("class", "family"):
            obs = frac(os.path.join(out, "peaks", s + ".obs.tsv"), lv)
            sh = [frac(os.path.join(out, "peaks", "%s.shuf%d.tsv" % (s, k)), lv) for k in range(1, nshuf + 1)
                  if os.path.exists(os.path.join(out, "peaks", "%s.shuf%d.tsv" % (s, k)))]
            pk[s][lv] = (obs, sh)
    if pk:
        for lv in ("class", "family"):
            with open(os.path.join(out, "tables", "peaks_repeats_%s.tsv" % lv), "w") as fh:
                fh.write("stage\tpeaks\t%s\t%% peaks overlapping\t%% shuffled (mean)\tlog2 obs/shuffled\n" % lv)
                for s in pk:
                    obs, sh = pk[s][lv]
                    for k in sorted(set(obs) | set().union(*[set(x) for x in sh]) if sh else set(obs)):
                        e = np.mean([x.get(k, 0) for x in sh]) if sh else np.nan
                        o = obs.get(k, 0)
                        fh.write("%s\t%d\t%s\t%.2f\t%.2f\t%.3f\n" % (s, pk[s]["n"], k, 100 * o, 100 * e,
                                                                     np.log2((o + 0.5 / pk[s]["n"]) / (e + 0.5 / pk[s]["n"]))))
        famp = [f for f in fams if fam_class.get(f) not in ("Simple_repeat", "Low_complexity")]
        fig, ax = plt.subplots(figsize=(max(8, 0.45 * len(famp) + 2), 4.2))
        xs = np.arange(len(famp))
        st_ = [s for s in STAGES if s in pk]
        w = 0.8 / max(len(st_), 1)
        for i_s, s in enumerate(st_):
            obs, sh = pk[s]["family"]
            hp = 0.5 / pk[s]["n"]           # half a peak as pseudocount
            v = [np.log2((obs.get(f, 0) + hp) / (np.mean([x.get(f, 0) for x in sh]) + hp)) if sh else 0
                 for f in famp]
            ax.bar(xs + (i_s - (len(st_) - 1) / 2) * w, v, width=w, color=STAGE_COL[s],
                   label="%s (%d peaks)" % (s, pk[s]["n"]))
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xticks(xs)
        ax.set_xticklabels(["%s (%s)" % (f, fam_class[f]) for f in famp], rotation=45, ha="right", fontsize=8)
        ax.set_ylabel("log2 % peaks overlapping / % shuffled")
        clean(ax, "y")
        ax.legend(frameon=False, fontsize=8)
        ax.set_title("Stage peaks (all replicates) overlapping repeat families vs %d shuffles" % nshuf,
                     loc="left", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(pdir, "peaks_repeat_overlap.png"), dpi=200)
        plt.close(fig)

    # console summary
    print("%-8s %-11s %12s %9s %12s %14s" % ("sample", "stage", "fragments", "MAPQ>=3", "in repeats", "in rep. MAPQ>=3"))
    for r in read_tsv(os.path.join(out, "tables", "repeats_summary.tsv")):
        print("%-8s %-11s %12s %8s%% %11s%% %13s%%" % (r["sample"], r["stage"], r["fragments"], r["% MAPQ>=3"],
                                                     r["% in repeats"], r["% in repeats (MAPQ>=3 only)"]))
    print("\nTables: %s/tables   Plots: %s" % (out, pdir))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 5)
