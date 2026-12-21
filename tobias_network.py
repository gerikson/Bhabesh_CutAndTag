#!/usr/bin/env python3
"""TF-TF network from TOBIAS BINDetect output (used by tobias.sh, steps 5 and 6).

  windows  GTF genes -> TSS windows (-UP/+DOWN, strand-aware), chromosome names as in genome.txt
  report   bound sites in TSS windows (network/hits_<cond>.tsv) + bindetect_results.txt
           -> tables and plots

Network rule (Bentsen et al. 2020): edge TF A -> TF B in a condition when a motif of A has at least
one bound site (BINDetect, that condition) in the promoter window of B, and, if an expression table
is given, A and B are both expressed in that condition. Motif names are mapped to mouse genes by
case-insensitive symbol match; dimer motifs (A::B) count for both genes.
"""
import argparse
import os
import re
import sys
from collections import defaultdict

import numpy as np


# ------------------------------------------------------------------------------------------------
def gtf_attr(s, key):
    m = re.search(key + r' "([^"]+)"', s)
    return m.group(1) if m else ""


def cmd_windows(a):
    chroms = {}
    for line in open(a.genome):
        c, l = line.split("\t")[:2]
        chroms[c] = int(l)
    nochr = not next(iter(chroms)).startswith("chr")
    rows, seen = [], set()
    op = __import__("gzip").open if a.gtf.endswith(".gz") else open
    with op(a.gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            c = f[0]
            c = c[3:] if nochr and c.startswith("chr") else (c if nochr or c.startswith("chr") else "chr" + c)
            if c not in chroms:
                continue
            name = gtf_attr(f[8], "gene_name") or gtf_attr(f[8], "gene_id")
            gid = gtf_attr(f[8], "gene_id").split(".")[0]
            if name in seen:          # one window per symbol (first annotation)
                continue
            seen.add(name)
            st = f[6]
            tss = int(f[3]) - 1 if st == "+" else int(f[4]) - 1
            s, e = (tss - a.up, tss + a.down + 1) if st == "+" else (tss - a.down, tss + a.up + 1)
            s, e = max(0, s), min(chroms[c], e)
            rows.append((c, s, e, name, gid, st))
    rows.sort(key=lambda r: (r[0].encode(), r[1]))   # same order as LC_ALL=C sort -k1,1 -k2,2n
    with open(a.out, "w") as o:
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")
    if a.tss:   # 1-bp TSS per gene, for nearest-gene assignment
        t = []
        for c, s, e, name, gid, st in rows:
            p = s + a.up if st == "+" else e - 1 - a.up
            p = min(max(p, s), e - 1)   # windows clipped at chromosome ends
            t.append((c, p, p + 1, name, gid, st))
        t.sort(key=lambda r: (r[0].encode(), r[1]))
        with open(a.tss, "w") as o:
            for r in t:
                o.write("\t".join(map(str, r)) + "\n")


# ------------------------------------------------------------------------------------------------
def read_tsv(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    return hdr, rows


# human motif names whose mouse gene has another symbol (GRCm38 / gencode m19)
ALIAS = {"tbxt": ["T", "Tbxt"], "tp53": ["Trp53"], "tp63": ["Trp63"], "tp73": ["Trp73"],
         "dux4": ["Dux", "Duxf3"], "zscan4": ["Zscan4c", "Zscan4d", "Zscan4a", "Zscan4b", "Zscan4e", "Zscan4f"],
         "tgif2lx": ["Tgif2lx1", "Tgif2lx2"], "tgif2ly": ["Tgif2lx1"], "ventx": ["Ventx"], "duxa": ["Duxbl1", "Duxbl2", "Duxbl3"], "pou5f1b": ["Pou5f1"],
         "znf384": ["Zfp384"], "znf143": ["Zfp143"], "znf281": ["Zfp281"], "znf263": ["Zfp263"],
         "znf740": ["Zfp740"], "znf148": ["Zfp148"], "znf410": ["Zfp410"], "znf416": ["Zfp416"],
         "znf524": ["Zfp524"], "znf75a": ["Zfp75"], "znf75d": ["Zfp75"], "znf282": ["Zfp282"],
         "znf317": ["Zfp317"], "znf331": ["Zfp331"], "znf341": ["Zfp341"], "znf460": ["Zfp460"],
         "znf135": ["Zfp135"], "znf136": ["Zfp136"], "znf140": ["Zfp140"], "znf16": ["Zfp16"],
         "znf189": ["Zfp189"], "znf214": ["Zfp214"], "znf257": ["Zfp257"], "znf320": ["Zfp320"],
         "znf449": ["Zfp449"], "znf454": ["Zfp454"], "znf549": ["Zfp549"], "znf667": ["Zfp667"],
         "znf680": ["Zfp680"], "znf682": ["Zfp682"], "znf708": ["Zfp708"], "znf768": ["Zfp768"],
         "znf8": ["Zfp128"], "znf85": ["Zfp85"], "znf93": ["Zfp93"], "znf354c": ["Zfp354c"],
         "znf354a": ["Zfp354a"], "znf418": ["Zfp418"], "znf436": ["Zfp436"], "znf530": ["Zfp530"],
         "znf574": ["Zfp574"], "znf610": ["Zfp610"], "znf652": ["Zfp652"], "znf701": ["Zfp701"],
         "znf784": ["Zfp784"], "znf281": ["Zfp281"], "znf324": ["Zfp324"], "znf331": ["Zfp331"]}


def lookup(q, lower2gene):
    q = q.lower()
    if q in lower2gene:
        return lower2gene[q]
    for alt in ALIAS.get(q, []):
        if alt.lower() in lower2gene:
            return lower2gene[alt.lower()]
    if q.startswith("znf"):                     # human ZNFxxx -> mouse Zfpxxx, if it exists
        return lower2gene.get("zfp" + q[3:])
    return None


def motif_genes(name, lower2gene, motif_id=""):
    """Motif name -> mouse genes. Handles JASPAR names (Pou5f1::Sox2, NFYA(var.2)), HOCOMOCO
    (SOX2_MOUSE.H11MO.0.A) and names with a motif id attached (Sox2_MA0143.4)."""
    for cand in (name, motif_id):
        cand = re.sub(r"\(var\.\d+\)", "", cand or "")
        cand = re.sub(r"\.H1[0-9]MO\..*$", "", cand)
        out = []
        for p in re.split(r"::|\+|\s+", cand):
            p = p.strip()
            for q in (p, re.sub(r"_(MOUSE|HUMAN)$", "", p), p.split("_")[0], re.sub(r"[_.]?(MA\d+\.\d+)$", "", p)):
                g = lookup(q, lower2gene)
                if g:
                    if g not in out:
                        out.append(g)
                    break
        if out:
            return out
    return []


def fnum(x):
    try:
        return float(x)
    except ValueError:
        return np.nan


def cmd_report(a):
    od = a.outdir
    conds = a.conds
    tdir, pdir = os.path.join(od, "tables"), os.path.join(od, "plots")
    os.makedirs(tdir, exist_ok=True)
    os.makedirs(pdir, exist_ok=True)

    # genes
    genes, id2name = [], {}
    for l in open(a.windows):
        f = l.rstrip("\n").split("\t")
        genes.append(f[3])
        id2name[f[4]] = f[3]
    lower2gene = {}
    for g in genes:
        lower2gene.setdefault(g.lower(), g)

    # BINDetect results
    hdr, rows = read_tsv(os.path.join(a.bindetect or os.path.join(od, "bindetect"), "bindetect_results.txt"))
    ix = {h: i for i, h in enumerate(hdr)}
    motifs = {}          # prefix -> dict
    for r in rows:
        pre, name = r[ix["output_prefix"]], r[ix["name"]]
        d = {"name": name, "id": r[ix.get("motif_id", 0)], "genes": motif_genes(name, lower2gene, r[ix["motif_id"]] if "motif_id" in ix else "")}
        for c in conds:
            d["score_" + c] = fnum(r[ix[c + "_mean_score"]]) if c + "_mean_score" in ix else np.nan
            d["bound_" + c] = fnum(r[ix[c + "_bound"]]) if c + "_bound" in ix else np.nan
        for h in hdr:
            if h.endswith("_change") or h.endswith("_pvalue"):
                d[h] = fnum(r[ix[h]])
        motifs[pre] = d
    diff_cols = [h for h in hdr if h.endswith("_change")]
    mapped = sum(1 for d in motifs.values() if d["genes"])
    print(f"   {len(motifs)} motifs, {mapped} mapped to mouse genes")
    un = [d["name"] for d in motifs.values() if not d["genes"]]
    with open(os.path.join(tdir, "motifs_unmapped.txt"), "w") as o:
        o.write("\n".join(un) + ("\n" if un else ""))
    if un:
        print(f"   not mapped ({len(un)}, see tables/motifs_unmapped.txt): {', '.join(un[:8])}{' ...' if len(un) > 8 else ''}")
    if not mapped:
        sys.exit("ERROR: no motif name matched a gene symbol of the GTF")
    tf2motifs = defaultdict(list)
    for pre, d in motifs.items():
        for g in d["genes"]:
            tf2motifs[g].append(pre)
    tfs = set(tf2motifs)

    # expression
    expressed = {c: None for c in conds}
    if a.expr:
        eh, er = read_tsv(a.expr)
        for c in conds:
            if c not in eh:
                print(f"   WARNING: no column {c} in {a.expr}; no expression filter for {c}")
                continue
            j = eh.index(c)
            s = set()
            for r in er:
                k = r[0].split(".")[0]
                g = id2name.get(k, r[0])
                if fnum(r[j]) >= a.expr_min:
                    s.add(g)
            expressed[c] = s
            print(f"   {c}: {len(s)} expressed genes, {len(s & tfs)} of {len(tfs)} TFs with a motif")

    def is_expr(g, c):
        return expressed[c] is None or g in expressed[c]

    # hits -> TF -> target (max over the TF's motifs)
    edges = {}           # cond -> {(tf, target): n}
    for c in conds:
        hp = os.path.join(od, "network", f"hits_{c}.tsv")
        e = {}
        tt = open(os.path.join(tdir, f"tf_targets_{c}.tsv"), "w")
        tt.write("TF\tmotif\ttarget\tn_bound_sites\ttarget_is_TF\tTF_expressed\ttarget_expressed\n")
        for l in open(hp):
            pre, tgt, n = l.rstrip("\n").split("\t")
            d = motifs.get(pre)
            if not d:
                continue
            n = int(n)
            for tf in d["genes"]:
                tt.write(f"{tf}\t{d['name']}\t{tgt}\t{n}\t{int(tgt in tfs)}\t{int(is_expr(tf, c))}\t{int(is_expr(tgt, c))}\n")
                if (a.targets == "all" or tgt in tfs) and n >= a.min_sites and is_expr(tf, c) and is_expr(tgt, c):
                    k = (tf, tgt)
                    e[k] = max(e.get(k, 0), n)
        tt.close()
        edges[c] = e
        what = "TF->TF" if a.targets == "tf" else "TF->gene"
        print(f"   {c}: {len(e)} {what} edges, {len({k[0] for k in e})} TFs -> {len({k[1] for k in e})} genes")

    # edge table (Cytoscape: import as network, source/target columns)
    allk = sorted(set().union(*[set(e) for e in edges.values()]))
    with open(os.path.join(tdir, "network_edges.tsv"), "w") as o:
        o.write("source\ttarget\t" + "\t".join(f"sites_{c}" for c in conds) + "\tn_conditions\tpresent_in\n")
        for k in allk:
            v = [edges[c].get(k, 0) for c in conds]
            pres = [c for c, x in zip(conds, v) if x]
            o.write(f"{k[0]}\t{k[1]}\t" + "\t".join(map(str, v)) + f"\t{len(pres)}\t{','.join(pres)}\n")

    # node table
    outd = {c: defaultdict(int) for c in conds}
    ind = {c: defaultdict(int) for c in conds}
    for c in conds:
        for s, t in edges[c]:
            outd[c][s] += 1
            ind[c][t] += 1

    def tf_val(tf, key, agg=np.nanmax):
        v = [motifs[p].get(key, np.nan) for p in tf2motifs[tf]]
        v = [x for x in v if not np.isnan(x)]
        return agg(v) if v else np.nan

    nodes = sorted(tfs)
    with open(os.path.join(tdir, "network_nodes.tsv"), "w") as o:
        cols = ["TF", "motifs"]
        for c in conds:
            cols += [f"expressed_{c}", f"out_degree_{c}", f"in_degree_{c}", f"footprint_score_{c}", f"bound_sites_{c}"]
        cols += diff_cols
        o.write("\t".join(cols) + "\n")
        for g in nodes:
            r = [g, ",".join(motifs[p]["name"] for p in tf2motifs[g])]
            for c in conds:
                r += [int(is_expr(g, c)), outd[c][g], ind[c][g], f"{tf_val(g, 'score_' + c):.4g}", f"{tf_val(g, 'bound_' + c):.0f}"]
            r += [f"{tf_val(g, h, lambda v: v[int(np.argmax(np.abs(v)))]):.4g}" for h in diff_cols]
            o.write("\t".join(map(str, r)) + "\n")

    # ---- plots
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm

    ref = diff_cols[0] if diff_cols else None

    if a.targets == "all":
        # target genes: how many TFs / bound sites per condition
        tg = sorted({k[1] for c in conds for k in edges[c]})
        with open(os.path.join(tdir, "target_genes.tsv"), "w") as o:
            o.write("gene\tis_TF\t" + "\t".join(f"n_TFs_{c}\tTFs_{c}" for c in conds) + "\n")
            by = {c: defaultdict(list) for c in conds}
            for c in conds:
                for (s_, t_) in edges[c]:
                    by[c][t_].append(s_)
            for g in tg:
                o.write(f"{g}\t{int(g in tfs)}\t" + "\t".join(f"{len(by[c][g])}\t{','.join(sorted(by[c][g]))}" for c in conds) + "\n")
        # TF x target gene matrix per condition
        for c in conds:
            e = edges[c]
            if not e:
                continue
            rows_ = sorted(outd[c], key=lambda g: (-outd[c][g], g))[:a.top]
            cnt = defaultdict(int)
            for (s_, t_) in e:
                if s_ in rows_:
                    cnt[t_] += 1
            cols_ = sorted(cnt, key=lambda g: (-cnt[g], g))[:80]
            m = np.array([[e.get((r, g), 0) for g in cols_] for r in rows_], float)
            fig, ax = plt.subplots(figsize=(max(6, 0.16 * len(cols_) + 3), max(5, 0.2 * len(rows_) + 2)))
            im = ax.imshow(np.log2(m + 1), aspect="auto", cmap="Blues", interpolation="nearest")
            ax.set_yticks(range(len(rows_)))
            ax.set_yticklabels([f"{r} ({outd[c][r]})" for r in rows_], fontsize=7)
            ax.set_xticks(range(len(cols_)))
            ax.set_xticklabels(cols_, rotation=90, fontsize=6)
            for lab in ax.get_xticklabels():
                if lab.get_text() in tfs:
                    lab.set_fontweight("bold")
            fig.colorbar(im, ax=ax, shrink=0.5, label="log2(bound sites + 1)")
            ax.set_title(f"{c}: top {len(rows_)} TFs (number of target genes) x their most shared target genes\n"
                         f"{len(e)} TF→gene edges, {len(set(t for _, t in e))} genes; bold = gene is a TF", fontsize=10)
            fig.tight_layout()
            fig.savefig(os.path.join(pdir, f"tf_target_matrix_{c}.png"), dpi=150)
            plt.close(fig)
        # targets per TF: condition 1 vs condition 2
        if len(conds) == 2:
            c1, c2 = conds
            allt = sorted(set(outd[c1]) | set(outd[c2]))
            x = np.array([outd[c1][g] for g in allt], float)
            y = np.array([outd[c2][g] for g in allt], float)
            fig, ax = plt.subplots(figsize=(6.5, 6))
            ax.scatter(x, y, s=12, c="#7cb5ec", edgecolor="none")
            lim = max(x.max(), y.max()) * 1.05 + 1
            ax.plot([0, lim], [0, lim], color="grey", lw=0.8, ls="--")
            for i in np.argsort(-np.abs(x - y))[:15]:
                ax.annotate(allt[i], (x[i], y[i]), fontsize=7, xytext=(3, 3), textcoords="offset points")
            ax.set_xlabel(f"target genes in {c1}")
            ax.set_ylabel(f"target genes in {c2}")
            ax.set_title("Target genes per TF (labelled: largest differences)", fontsize=10)
            for s_ in ("top", "right"):
                ax.spines[s_].set_visible(False)
            fig.tight_layout()
            fig.savefig(os.path.join(pdir, "targets_per_TF_scatter.png"), dpi=150)
            plt.close(fig)

    for c in (conds if a.targets == "tf" else []):
        e = edges[c]
        if not e:
            continue
        deg = defaultdict(int)
        for s, t in e:
            deg[s] += 1
            deg[t] += 1
        top = sorted(deg, key=lambda g: (-outd[c][g], -deg[g], g))[:a.top]
        top = sorted(top, key=lambda g: -outd[c][g])
        n = len(top)
        ang = np.linspace(0, 2 * np.pi, n, endpoint=False) + np.pi / 2
        pos = {g: (np.cos(t), np.sin(t)) for g, t in zip(top, ang)}
        fig, ax = plt.subplots(figsize=(10, 10))
        sub = [(s, t) for s, t in e if s in pos and t in pos and s != t]
        for s, t in sub:
            (x1, y1), (x2, y2) = pos[s], pos[t]
            ax.annotate("", xy=(x2 * 0.97, y2 * 0.97), xytext=(x1, y1),
                        arrowprops=dict(arrowstyle="-|>", lw=0.5, color="#555555", alpha=0.35,
                                        shrinkA=6, shrinkB=6, connectionstyle="arc3,rad=0.15"))
        self_loops = {s for s, t in e if s == t}
        od_ = np.array([outd[c][g] for g in top], float)
        size = 60 + 900 * od_ / max(od_.max(), 1)
        if ref:
            col = np.array([tf_val(g, ref, lambda v: v[int(np.argmax(np.abs(v)))]) for g in top])
            col = np.nan_to_num(col)
            lim = max(np.abs(col).max(), 1e-6)
            sc = ax.scatter([pos[g][0] for g in top], [pos[g][1] for g in top], s=size, c=col, cmap="RdBu_r",
                            norm=TwoSlopeNorm(0, -lim, lim), edgecolor="k", lw=0.6, zorder=3)
            cb = fig.colorbar(sc, ax=ax, shrink=0.4, pad=0.02)
            # which end means "more binding in which condition": read off the mean scores
            c1, c2 = next(((x, y) for x in conds for y in conds if x != y and ref == f"{x}_{y}_change"), (None, None))
            lab = f"BINDetect {ref}"
            if c1:
                d = np.array([[m[ref], m["score_" + c1] - m["score_" + c2]] for m in motifs.values()], float)
                d = d[~np.isnan(d).any(1)]
                if len(d) > 2 and np.std(d[:, 0]) > 0 and np.std(d[:, 1]) > 0:
                    hi, lo = (c1, c2) if np.corrcoef(d.T)[0, 1] > 0 else (c2, c1)
                    lab = f"differential binding\n(red: higher in {hi}, blue: higher in {lo})"
            cb.set_label(lab)
        else:
            ax.scatter([pos[g][0] for g in top], [pos[g][1] for g in top], s=size, c="#7cb5ec",
                       edgecolor="k", lw=0.6, zorder=3)
        for g, t in zip(top, ang):
            x, y = pos[g]
            ha = "left" if np.cos(t) >= 0 else "right"
            ax.text(x * 1.12, y * 1.12, g + (" ⟲" if g in self_loops else ""), ha=ha, va="center", fontsize=9,
                    rotation=np.degrees(t) if np.cos(t) >= 0 else np.degrees(t) + 180, rotation_mode="anchor")
        ax.set_xlim(-1.45, 1.45)
        ax.set_ylim(-1.45, 1.45)
        ax.set_aspect("equal")
        ax.axis("off")
        filt = "expressed TFs" if expressed[c] is not None else "no expression filter"
        ax.set_title(f"{c}: TF→TF network, top {n} TFs by out-degree ({filt})\n"
                     f"{len(e)} edges in total; {len(sub)} drawn; node size = out-degree; ⟲ = binds own promoter",
                     fontsize=11)
        fig.savefig(os.path.join(pdir, f"network_{c}.png"), dpi=150, bbox_inches="tight")
        plt.close(fig)

    # hubs: out-degree per condition
    k = 25
    fig, axs = plt.subplots(1, len(conds), figsize=(3.2 * len(conds) + 1, 7), squeeze=False)
    for ax, c in zip(axs[0], conds):
        h = sorted(outd[c].items(), key=lambda x: -x[1])[:k][::-1]
        if h:
            ax.barh([x[0] for x in h], [x[1] for x in h], color="#7cb5ec")
        ax.set_title(c)
        ax.set_xlabel("TFs regulated (out-degree)" if a.targets == "tf" else "target genes")
        ax.tick_params(axis="y", labelsize=8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.suptitle(f"Top {k} hub TFs per condition")
    fig.tight_layout()
    fig.savefig(os.path.join(pdir, "network_hubs.png"), dpi=150)
    plt.close(fig)

    # footprint scores of the most variable TFs (needs >= 2 conditions)
    if len(conds) >= 2:
        sc = np.array([[tf_val(g, "score_" + c) for c in conds] for g in nodes])
        ok = ~np.isnan(sc).any(1)
        g2, sc = [g for g, o in zip(nodes, ok) if o], sc[ok]
        if len(g2):
            var = sc.max(1) - sc.min(1)
            o = np.argsort(-var)[:40]
            z = sc[o] - sc[o].mean(1, keepdims=True)
            fig, ax = plt.subplots(figsize=(1.2 * len(conds) + 3, 10))
            lim = np.abs(z).max() or 1
            im = ax.imshow(z, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
            ax.set_yticks(range(len(o)))
            ax.set_yticklabels([g2[i] for i in o], fontsize=8)
            ax.set_xticks(range(len(conds)))
            ax.set_xticklabels(conds, rotation=45, ha="right")
            fig.colorbar(im, ax=ax, shrink=0.5, label="mean footprint score\n(centred per TF)")
            ax.set_title("TFs with the largest footprint\nchange between conditions")
            fig.tight_layout()
            fig.savefig(os.path.join(pdir, "footprint_scores_variable.png"), dpi=150)
            plt.close(fig)
    print(f"   tables: {tdir}/network_{{edges,nodes}}.tsv, tf_targets_<cond>.tsv")
    if a.targets == "tf":
        print(f"   plots:  {pdir}/network_<cond>.png, network_hubs.png, footprint_scores_variable.png")
    else:
        print(f"   tables: {tdir}/target_genes.tsv, peak_genes_<cond>.tsv")
        print(f"   plots:  {pdir}/tf_target_matrix_<cond>.png, targets_per_TF_scatter.png, network_hubs.png, "
              "footprint_scores_variable.png")


# ------------------------------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    w = sp.add_parser("windows")
    w.add_argument("--gtf", required=True)
    w.add_argument("--genome", required=True, help="chromosome<TAB>length, naming to use")
    w.add_argument("--up", type=int, default=10000)
    w.add_argument("--down", type=int, default=1000)
    w.add_argument("--out", required=True)
    w.add_argument("--tss", help="also write 1-bp TSS bed here")
    r = sp.add_parser("report")
    r.add_argument("--outdir", required=True)
    r.add_argument("--bindetect", help="BINDetect folder (default OUTDIR/bindetect)")
    r.add_argument("--conds", nargs="+", required=True)
    r.add_argument("--windows", required=True)
    r.add_argument("--expr")
    r.add_argument("--expr-min", type=float, default=1.0)
    r.add_argument("--min-sites", type=int, default=1)
    r.add_argument("--top", type=int, default=40)
    r.add_argument("--targets", choices=["tf", "all"], default="tf",
                   help="tf: edges to TF genes only (TF-TF network); all: to every gene")
    a = p.parse_args()
    {"windows": cmd_windows, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    main()
