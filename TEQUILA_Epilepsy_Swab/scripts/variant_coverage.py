#!/usr/bin/env python3
"""How well the swab reads cover known patient variants of the target genes.

Input: a variant table (tab- or |-separated, header with a gene column and a nucleotide (c.) column; protein and
pathogenicity columns are used when present). c. positions are read on the gene's canonical (MANE Select)
transcript from the GTF. Rows that are not c. variants of a target gene (copy-number changes, exon deletions, other
genes) are listed in variants_skipped.tsv with the reason. The table holds patient information: keep it outside the
repository.

For every variant and swab (gene reads, i.e. the gene-filtered BAMs):
  * exonic variants: reads with an aligned base at the variant (for a multi-base variant: at its first and last
    exonic base)
  * intronic / splice-site variants (c.N+k, c.N-k): reads with an aligned base at the site (rare: unspliced RNA), plus
    reads that splice across the intron holding the site. Spliced reads do not contain the variant base: they show
    the junction the variant may change, not the variant. Figures and variant_readout_summary.tsv keep the two
    readouts apart.
The reference base of every substitution (and the deleted / duplicated bases when given) is checked against the
genome, which catches a c. numbering on a different transcript.

Outputs (--outdir): variant_coverage.tsv, variants_skipped.tsv, variant_coverage_<GENE>.{pdf,png} (coverage of all
swabs with the variant positions, and reads per variant and swab), variant_coverage_summary.{pdf,png},
variant_types.{pdf,png,tsv} (variant types per gene, pathogenicity, positions along the transcript).
"""
import argparse
import csv
import os
import re
import sys
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pysam
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import ConnectionPatch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figure_style import IntronShrink, canonical_model  # noqa: E402

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9, "axes.linewidth": 0.8, "pdf.fonttype": 42, "savefig.facecolor": "white"})
CONSEQ_COLORS = {"Missense": "#3A8DC4", "Nonsense": "#C00000", "Frameshift": "#EC7B02", "In-frame indel": "#57B45B",
                 "Splice site / intronic": "#8E44AD", "Synonymous": "#999999", "Other": "#555555"}
DEPTH_BINS = [0, 1, 10, 20, 10 ** 9]
DEPTH_COLORS = ["#F2F2F2", "#FED976", "#FD8D3C", "#BD0026"]
JUNC_COLORS = ["#F2F2F2", "#C6DBEF", "#6BAED6", "#08519C"]
COMP = str.maketrans("ACGTN", "TGCAN")
POS = r"[-*]?\d+(?:[+-]\d+)?"
HGVS = re.compile(r"c\.(" + POS + r"(?:_" + POS + r")?)((?:[ACGT]>[ACGT])|delins[ACGT0-9]*|del[ACGT0-9]*(?:ins[ACGT0-9]+)?|"
                  r"dup[ACGT0-9]*|ins[ACGT0-9]+)?")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--variants", required=True)
    p.add_argument("--genes", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--sample-sheet", required=True)
    p.add_argument("--bam-pattern", required=True, help="gene reads: path with {gene} and {sample}")
    p.add_argument("--outdir", required=True)
    return p.parse_args()


# ------------------------------------------------------------------------------------------------ input

def read_variants(path, genes):
    text = open(path, encoding="utf-8", errors="replace").read().splitlines()
    sep = "|" if "|" in text[0] and "\t" not in text[0] else "\t"
    header = [h.strip().lower() for h in text[0].split(sep)]

    def col(*keys):
        for i, h in enumerate(header):
            if any(k in h for k in keys):
                return i
        return None
    ig, ic, ip, ipath = col("gene"), col("nucleotide", "c."), col("amino", "protein"), col("pathogen")
    kept, skipped = [], []
    for line in text[1:]:
        f = [x.strip() for x in line.split(sep)]
        if not any(f):
            continue
        f += [""] * (len(header) - len(f))
        raw_gene = f[ig] if ig is not None else ""
        m = re.match(r"([A-Za-z0-9]+)", raw_gene)
        gene = m.group(1).upper() if m else ""
        blob = " ".join(x for x in (f[ic] if ic is not None else "", raw_gene) if x)
        squeezed = re.sub(r"[\s()]", "", blob)
        hit = HGVS.search(squeezed)
        protein = f[ip] if ip is not None and f[ip] else (re.search(r"p\.[^\s,]+", blob).group(0)
                                                          if re.search(r"p\.[^\s,]+", blob) else "")
        rec = {"gene": gene, "given": blob.strip(), "protein": protein.strip(),
               "pathogenicity": f[ipath] if ipath is not None else ""}
        if gene not in genes:
            skipped.append((rec, "not a target gene" if gene else "no gene"))
        elif not hit:
            skipped.append((rec, "not a c. variant (copy-number change, exon deletion or breakpoints)"))
        else:
            rec["hgvs"] = "c." + hit.group(1) + (hit.group(2) or "")
            rec["pos"], rec["change"] = hit.group(1), hit.group(2) or ""
            kept.append(rec)
    return kept, skipped


# ------------------------------------------------------------------------------------------------ c. -> genome

class CdnaMap:
    def __init__(self, model):
        self.strand = model["strand"]
        exons = model["exons"] if self.strand == "+" else model["exons"][::-1]
        self.tx = []  # genomic position of every transcript base, 5' -> 3'
        for s, e in exons:
            rng = range(s, e + 1) if self.strand == "+" else range(e, s - 1, -1)
            self.tx.extend(rng)
        cds = sorted(model["cds"])
        start = cds[0][0] if self.strand == "+" else cds[-1][1]
        self.c1 = self.tx.index(start)
        self.cds_len = sum(e - s + 1 for s, e in cds)
        self.exonic = set(self.tx)
        self.dir = 1 if self.strand == "+" else -1

    def base(self, spec):
        """c. position spec ('123', '-45', '*10', '123+5', '124-2') -> (genomic position, intronic offset)."""
        m = re.fullmatch(r"([-*]?)(\d+)(?:([+-])(\d+))?", spec)
        kind, n = m.group(1), int(m.group(2))
        if kind == "-":
            i = self.c1 - n
        elif kind == "*":
            i = self.c1 + self.cds_len + 2 + n  # after the stop codon
        else:
            i = self.c1 + n - 1
        if not 0 <= i < len(self.tx):
            raise ValueError("outside the transcript")
        g = self.tx[i]
        off = 0
        if m.group(3):
            off = int(m.group(4)) * (1 if m.group(3) == "+" else -1)
        return g + off * self.dir, off, g


def locate(rec, cmap):
    pos, change = rec["pos"], rec["change"]
    parts = pos.split("_")
    # "c.1022-1030delins" / "c.2955-2958del": a range written with a dash
    m = re.fullmatch(r"(\d+)-(\d+)", pos)
    if m and change[:3] in ("del", "dup", "ins") and int(m.group(2)) > int(m.group(1)):
        parts = [m.group(1), m.group(2)]
        rec["note"] = "range written with '-' read as {}_{}".format(*parts)
    ends = [cmap.base(p) for p in parts]
    gpos = sorted(g for g, _, _ in ends)
    rec["g_start"], rec["g_end"] = gpos[0], gpos[-1]
    rec["intronic"] = any(off != 0 for _, off, _ in ends)
    rec["anchor"] = [anchor for _, _, anchor in ends]  # nearest exonic base of each end
    return rec


def ref_check(rec, fasta, chrom, strand):
    ch = rec["change"]
    if ">" in ch:
        want = ch[0]
        got = fasta.fetch(chrom, rec["g_start"] - 1, rec["g_start"]).upper()
        got = got.translate(COMP) if strand == "-" else got
        return "match" if got == want else "MISMATCH (genome {})".format(got)
    m = re.match(r"(?:del|dup)([ACGT]+)", ch)
    if m and not rec["intronic"]:
        want = m.group(1)
        seq = fasta.fetch(chrom, rec["g_start"] - 1, rec["g_end"]).upper()
        seq = seq.translate(COMP)[::-1] if strand == "-" else seq
        if len(want) == len(seq):
            return "match" if seq == want else "MISMATCH (genome {})".format(seq)
    return "not checked"


def consequence(rec):
    """variant type from the protein change, else from the nucleotide change."""
    p = re.sub(r"^P\.", "p.", rec["protein"].replace(" ", ""))
    if rec["intronic"] or "p.?" in p or "p.(?)" in p:
        return "Splice site / intronic"
    if "fs" in p.lower():
        return "Frameshift"
    if "=" in p:
        return "Synonymous"
    if re.search(r"\*|Ter|X\d*\)?\.?$", p):
        return "Nonsense"
    if re.search(r"del|dup|ins", p):
        return "In-frame indel"
    if re.search(r"p\.\(?[A-Za-z]{1,3}\d+[A-Za-z]{1,3}\)?\.?$", p):
        return "Missense"
    ch = rec["change"]
    if ch.startswith(("del", "dup", "ins")):
        n = len(re.sub(r"[^ACGT]", "", ch.replace("del", "", 1)))
        return "Frameshift" if n % 3 else "In-frame indel"
    return "Other"


# ------------------------------------------------------------------------------------------------ reads

def depth(bam_path, chrom, rec):
    """(reads with aligned bases at the variant, reads splicing across the intron holding an intronic site)."""
    if not os.path.exists(bam_path):
        return 0, 0
    lo, hi = rec["g_start"], rec["g_end"]
    if rec["intronic"]:
        sites = {lo, hi}
    else:
        sites = {min(rec["anchor"]), max(rec["anchor"])}
    n_base = n_junc = 0
    with pysam.AlignmentFile(bam_path) as bam:
        for r in bam.fetch(chrom, lo - 1, hi):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            covered = set()
            for s, e in r.get_blocks():
                for x in sites:
                    if s < x <= e:
                        covered.add(x)
            if covered == sites or (rec["intronic"] and covered):
                n_base += 1
                continue
            if rec["intronic"]:
                pos = r.reference_start
                for op, ln in r.cigartuples or ():
                    if op == 3 and pos < lo and hi <= pos + ln:
                        n_junc += 1
                        break
                    if op in (0, 2, 3, 7, 8):
                        pos += ln
    return n_base, n_junc


def exon_of(model, gpos):
    """index (genomic order) of the canonical exon holding gpos, else None."""
    for k, (a, b) in enumerate(model["exons"]):
        if a <= gpos <= b:
            return k
    return None


def consequence_reads(bam_path, chrom, model, k):
    """reads that can show the splicing consequence at canonical exon k: reads with aligned bases in both flanking
    exons (k-1 and k+1; one side only for a first or last exon). Returns (spanning, with exon k, skipping exon k,
    other), where 'skipping' = a junction straight from exon k-1 to k+1 and 'other' = spanning reads that neither
    include the whole exon nor skip it (e.g. a retained intron or a shifted splice site)."""
    if not os.path.exists(bam_path):
        return 0, 0, 0, 0
    ex = model["exons"]
    up = ex[k - 1] if k > 0 else None
    down = ex[k + 1] if k + 1 < len(ex) else None
    lo = (up or ex[k])[0]
    hi = (down or ex[k])[1]
    n = inc = skip = other = 0
    with pysam.AlignmentFile(bam_path) as bam:
        for r in bam.fetch(chrom, lo - 1, hi):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            blocks = [(s + 1, e) for s, e in r.get_blocks()]
            hit = lambda iv: iv is not None and any(s <= iv[1] and iv[0] <= e for s, e in blocks)  # noqa: E731
            flanks = [iv for iv in (up, down) if iv is not None]
            if not flanks or not all(hit(iv) for iv in flanks):
                continue
            n += 1
            a, b = ex[k]
            covered = sum(max(0, min(e, b) - max(s, a) + 1) for s, e in blocks)
            juncs = set()
            pos = r.reference_start
            for op, ln in r.cigartuples or ():
                if op == 3:
                    juncs.add((pos + 1, pos + ln))
                if op in (0, 2, 3, 7, 8):
                    pos += ln
            if up is not None and down is not None and (up[1] + 1, down[0] - 1) in juncs:
                skip += 1
            elif covered >= 0.9 * (b - a + 1):
                inc += 1
            else:
                other += 1
    return n, inc, skip, other


def consequence_figure(gene, model, variants, samples, out):
    """per variant and swab: reads joining the two exons flanking the variant's exon (reads that would show exon
    skipping, intron retention or a shifted splice site in a patient), with the exon's inclusion in these swabs."""
    if not variants:
        return
    order = sorted(variants, key=lambda v: v["g_start"] * (1 if model["strand"] == "+" else -1))
    W, H = 13.0, 4.6
    fig = plt.figure(figsize=(W, H))
    axh = fig.add_axes([1.2 / W, 1.55 / H, (W - 1.5) / W, 2.0 / H])
    mat = np.array([[v["span"][s][0] for v in order] for s in samples], float)
    cmap = ListedColormap(JUNC_COLORS)
    axh.imshow(mat, aspect="auto", cmap=cmap, norm=BoundaryNorm(DEPTH_BINS, cmap.N), interpolation="nearest")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            axh.text(j, i, "{:.0f}".format(mat[i, j]), ha="center", va="center", fontsize=5.5,
                     color="white" if mat[i, j] >= 20 else "black")
    axh.set_yticks(range(len(samples)))
    axh.set_yticklabels([s.replace("_", " ") for s in samples], fontsize=10)
    axh.set_xticks(range(len(order)))
    axh.set_xticklabels([v["hgvs"] for v in order], rotation=90, fontsize=7)
    for lbl, v in zip(axh.get_xticklabels(), order):
        lbl.set_color(CONSEQ_COLORS[v["consequence"]])
    axh.tick_params(length=0)
    # top strip: the variant's exon (transcript order) and its inclusion in the swabs, pooled
    axt = fig.add_axes([1.2 / W, 3.6 / H, (W - 1.5) / W, 0.55 / H], sharex=axh)
    for j, v in enumerate(order):
        n = sum(v["span"][s][0] for s in samples)
        inc = sum(v["span"][s][1] for s in samples)
        axt.text(j, 0.72, "e{}".format(v["exon_number"]), ha="center", va="center", fontsize=6.5)
        axt.text(j, 0.25, "{:.0f}".format(inc / n * 100) if n else "-", ha="center", va="center", fontsize=6.5,
                 color="#08519C")
    axt.set_ylim(0, 1)
    axt.axis("off")
    fig.text(0.2 / W, 3.6 / H + 0.72 * 0.55 / H, "Exon", fontsize=9, va="center")
    fig.text(0.2 / W, 3.6 / H + 0.25 * 0.55 / H, "Inclusion (%)", fontsize=9, va="center", color="#08519C")
    fig.legend([Rectangle((0, 0), 1, 1, color=c, ec="#999999", lw=0.4) for c in JUNC_COLORS],
               ["0", "1-9", "10-19", ">= 20"], loc="upper right", bbox_to_anchor=(1 - 0.3 / W, 0.04), ncol=4,
               frameon=False, fontsize=12, title="Reads joining the two neighbouring exons", title_fontsize=12)
    fig.savefig(out + ".pdf", bbox_inches="tight")
    fig.savefig(out + ".png", dpi=250, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------------------------------------ figures

def gene_figure(gene, model, variants, samples, kits_of, cov_sum, glo, out):
    if not variants:
        return
    shrink = IntronShrink(model["exons"], intron_fraction=0.35)
    order = sorted(variants, key=lambda v: v["g_start"] * (1 if model["strand"] == "+" else -1))
    W, H = 13.0, 6.4
    fig = plt.figure(figsize=(W, H))
    # coverage of all swabs with the variant positions
    ax = fig.add_axes([0.7 / W, 4.55 / H, (W - 1.0) / W, 1.5 / H])
    lo, hi = model["exons"][0][0], model["exons"][-1][1]
    pos = np.arange(lo, hi + 1)
    x = shrink(pos + 0.5)
    bins = 900
    idx = np.minimum((x * bins).astype(int), bins - 1)
    y = np.bincount(idx, weights=cov_sum[lo - glo: hi - glo + 1], minlength=bins) / np.maximum(
        np.bincount(idx, minlength=bins), 1)
    ax.fill_between(np.linspace(0, 1, bins + 1), np.append(y, y[-1]), step="post", color="#708090", lw=0)
    for v in order:
        ax.axvline(float(shrink(v["g_start"])), color=CONSEQ_COLORS[v["consequence"]], lw=0.8, alpha=0.9)
    ax.set_xlim(-0.005, 1.005)
    ax.set_ylabel("Reads, all swabs")
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
    ax.set_xticks([])
    ax.set_title("{}: read coverage of the 8 swabs (summed) and patient variant positions".format(gene),
                 loc="left", fontsize=10, fontstyle="normal")
    # gene model
    axm = fig.add_axes([0.7 / W, 4.2 / H, (W - 1.0) / W, 0.3 / H])
    axm.set_xlim(-0.005, 1.005)
    axm.set_ylim(-1, 1)
    axm.axis("off")
    axm.plot([shrink(lo), shrink(hi + 1)], [0, 0], color="black", lw=0.8)
    for s, e in model["exons"]:
        axm.add_patch(Rectangle((shrink(s), -0.6), max(shrink(e + 1) - shrink(s), 0.0015), 1.2, color="black"))
    # heatmap per variant and swab. Exonic variants: reads with an aligned base at the variant (the variant is read).
    # Intronic / splice-site variants: reads spliced across the variant's intron (the junction the variant may change;
    # the variant base itself is not in mature mRNA), shown in a second colour scale.
    axh = fig.add_axes([0.7 / W, 1.55 / H, (W - 1.0) / W, 1.55 / H])
    intr = np.array([v["intronic"] for v in order])
    mat = np.array([[v["junction"][s] if v["intronic"] else v["base"][s] for v in order] for s in samples], float)
    cmap = ListedColormap(DEPTH_COLORS)
    cmap_j = ListedColormap(JUNC_COLORS)
    axh.imshow(np.ma.masked_where(np.broadcast_to(intr, mat.shape), mat), aspect="auto", cmap=cmap,
               norm=BoundaryNorm(DEPTH_BINS, cmap.N), interpolation="nearest")
    axh.imshow(np.ma.masked_where(np.broadcast_to(~intr, mat.shape), mat), aspect="auto", cmap=cmap_j,
               norm=BoundaryNorm(DEPTH_BINS, cmap_j.N), interpolation="nearest")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            axh.text(j, i, "{:.0f}".format(mat[i, j]), ha="center", va="center", fontsize=5,
                     color="white" if mat[i, j] >= 20 else "black")
    axh.set_yticks(range(len(samples)))
    axh.set_yticklabels([s.replace("_", " ") for s in samples], fontsize=8)
    axh.set_xticks(range(len(order)))
    axh.set_xticklabels([v["hgvs"] for v in order], rotation=90, fontsize=6)
    for lbl, v in zip(axh.get_xticklabels(), order):
        lbl.set_color(CONSEQ_COLORS[v["consequence"]])
    axh.tick_params(length=0)
    n = len(order)
    for j, v in enumerate(order):
        fig.add_artist(ConnectionPatch((float(shrink(v["g_start"])), -0.6), (j, -0.5), "data", "data", axesA=axm,
                                       axesB=axh, color=CONSEQ_COLORS[v["consequence"]], lw=0.4, alpha=0.6))
    # legends
    handles = [Rectangle((0, 0), 1, 1, color=c) for c in CONSEQ_COLORS.values()]
    used = [k for k in CONSEQ_COLORS if any(v["consequence"] == k for v in order)]
    fig.legend([handles[list(CONSEQ_COLORS).index(k)] for k in used], used, loc="upper left",
               bbox_to_anchor=(0.7 / W, -0.01), ncol=3, frameon=False, fontsize=12, title="Variant type",
               title_fontsize=12)
    fig.legend([Rectangle((0, 0), 1, 1, color=c, ec="#999999", lw=0.4) for c in DEPTH_COLORS],
               ["0", "1-9", "10-19", ">= 20"], loc="upper right", bbox_to_anchor=(1 - 0.3 / W, -0.01), ncol=4,
               frameon=False, fontsize=12, title="Exonic variants: reads with the variant base", title_fontsize=12)
    if intr.any():
        fig.legend([Rectangle((0, 0), 1, 1, color=c, ec="#999999", lw=0.4) for c in JUNC_COLORS],
                   ["0", "1-9", "10-19", ">= 20"], loc="upper right", bbox_to_anchor=(1 - 0.3 / W, -0.13), ncol=4,
                   frameon=False, fontsize=12,
                   title="Intronic variants: reads across their junction", title_fontsize=12)
    fig.savefig(out + ".pdf", bbox_inches="tight")   # the legends sit below the figure area
    fig.savefig(out + ".png", dpi=250, bbox_inches="tight")
    plt.close(fig)


def summary_figure(genes, variants, samples, kits_of, out):
    """per gene and swab: exonic variants with >= 20 reads at the variant base (read directly), and intronic variants
    with >= 20 reads across their junction (junction testable; the variant base is not read)."""
    fig, axes = plt.subplots(1, len(genes), figsize=(5.0 * len(genes), 3.6), squeeze=False)
    fig.subplots_adjust(left=0.07, right=0.95, top=0.86, bottom=0.33, wspace=0.25)
    for ax, g in zip(axes[0], genes):
        vs = [v for v in variants if v["gene"] == g]
        ex = [v for v in vs if not v["intronic"]]
        it = [v for v in vs if v["intronic"]]
        x = np.arange(len(samples))
        a_ = [sum(v["base"][s] >= 20 for v in ex) for s in samples]
        b_ = [sum(v["junction"][s] >= 20 for v in it) for s in samples]
        ax.bar(x, a_, width=0.75, color="#BD0026", label="exonic: variant read (>= 20 reads)")
        ax.bar(x, b_, bottom=a_, width=0.75, color="#08519C", label="intronic: reads across its junction (>= 20; variant base not read)")
        for xi, u, w in zip(x, a_, b_):
            ax.text(xi, u + w + 0.4, "{}+{}".format(u, w) if it else str(u), ha="center", va="bottom", fontsize=7)
        ax.axhline(len(ex), color="#BD0026", lw=0.8, ls="--")
        ax.axhline(len(vs), color="#555555", lw=0.8, ls="--")
        ax.text(len(samples) - 0.5, len(ex), "{} exonic".format(len(ex)), ha="right", va="bottom", fontsize=7.5,
                color="#BD0026")
        ax.text(len(samples) - 0.5, len(vs), "{} in total".format(len(vs)), ha="right", va="bottom", fontsize=7.5)
        ax.set_xticks(x)
        ax.set_xticklabels([s.replace("_", " ") for s in samples], rotation=-30, ha="left", rotation_mode="anchor")
        ax.set_ylabel("Patient variants")
        ax.set_ylim(0, len(vs) * 1.15 + 1)
        ax.set_title(g, fontstyle="italic", fontsize=11)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    h, l = axes[0][0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=8, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=300)
    plt.close(fig)


def readout_summary(genes, variants, samples, out):
    """counts only (no variant names): per gene and location, variants reaching 20 reads in at least one swab and in
    a typical swab (median of the swabs), by readout."""
    rows = []
    for g in genes:
        for loc, intronic in (("exonic", False), ("intronic", True)):
            vs = [v for v in variants if v["gene"] == g and v["intronic"] == intronic]
            if not vs:
                continue
            base_any = sum(1 for v in vs if max(v["base"].values()) >= 20)
            junc_any = sum(1 for v in vs if max(v["junction"].values()) >= 20) if intronic else 0
            base_med = float(np.median([sum(v["base"][s] >= 20 for v in vs) for s in samples]))
            junc_med = float(np.median([sum(v["junction"][s] >= 20 for v in vs) for s in samples])) if intronic \
                else 0.0
            rows.append((g, loc, len(vs), base_any, junc_any, base_med, junc_med))
    with open(out, "w") as fh:
        fh.write("gene\tlocation\tvariants\tvariant_base_ge20_any_swab\tjunction_ge20_any_swab\t"
                 "variant_base_ge20_median_swab\tjunction_ge20_median_swab\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    return rows


def types_figure(genes, variants, models, out):
    """background for the variant slides: which kinds of patient variants, where along the transcript."""
    genes = [g for g in genes if any(v["gene"] == g for v in variants)]
    if not genes:
        return
    order = [k for k in CONSEQ_COLORS if any(v["consequence"] == k for v in variants)]
    fig, axes = plt.subplots(len(genes), 2, figsize=(13.0, 2.3 * len(genes) + 1.0), squeeze=False,
                             gridspec_kw={"width_ratios": [1, 2.6]})
    fig.subplots_adjust(left=0.04, right=0.98, top=1 - 0.75 / (2.3 * len(genes) + 1.0),
                        bottom=0.2 / len(genes) + 0.08, wspace=0.12,
                        hspace=0.75)
    rows = []
    for (axb, axl), g in zip(axes, genes):
        vs = [v for v in variants if v["gene"] == g]
        n = Counter(v["consequence"] for v in vs)
        left = 0
        for k in order:
            if n[k]:
                axb.barh(0, n[k], left=left, color=CONSEQ_COLORS[k], height=0.6, edgecolor="white", lw=0.6)
                if n[k] >= max(2, len(vs) * 0.06):
                    axb.text(left + n[k] / 2, 0, str(n[k]), ha="center", va="center", fontsize=8, color="white",
                             fontweight="bold")
                left += n[k]
            rows.append((g, "type", k, n[k]))
        axb.set_xlim(0, int(np.ceil((len(vs) + 1) / 10.0) * 10))   # the axis runs past the total
        axb.set_ylim(-0.6, 0.6)
        axb.set_yticks([])
        axb.set_xlabel("Variants", fontsize=10)
        axb.tick_params(labelsize=9)
        entries = sum(v["n_listed"] for v in vs)
        path = Counter(re.sub(r"\s+", " ", v["pathogenicity"].strip().lower()) or "not given" for v in vs)
        axb.set_title("{}: {} variants".format(g, len(vs)), loc="left", fontsize=11, fontweight="bold")
        for k, c in path.items():
            rows.append((g, "pathogenicity", k, c))
        rows.append((g, "entries", "", entries))
        for side in ("top", "right", "left"):
            axb.spines[side].set_visible(False)
        # positions on the gene (pre-mRNA): exons as boxes (coding part tall, UTR short), introns as a line,
        # introns shortened; 5' to 3' left to right; intronic variants sit in their intron
        m = models[g]
        shrink = IntronShrink(m["exons"], intron_fraction=0.4)
        flip = m["strand"] == "-"
        X = lambda gpos: float(1 - shrink(gpos) if flip else shrink(gpos))  # noqa: E731
        axl.plot([0, 1], [0, 0], color="#333333", lw=0.8, zorder=1)
        for a_, b_ in m["exons"]:
            cuts = sorted({a_, b_ + 1} | {c for cs, ce in m["cds"] for c in (cs, ce + 1) if a_ < c <= b_})
            for u, w in zip(cuts, cuts[1:]):
                in_cds = any(cs <= u and w - 1 <= ce for cs, ce in m["cds"])
                h = 0.32 if in_cds else 0.16
                x1, x2 = sorted((X(u), X(w)))
                axl.add_patch(Rectangle((x1, -h / 2), max(x2 - x1, 0.0015), h, facecolor="#8C9AA8",
                                        edgecolor="#333333", lw=0.4, zorder=2))
        for v in vs:
            x = X(v["g_start"])
            y = 0.8
            axl.plot([x, x], [0.17, y], color="#999999", lw=0.6, zorder=1)
            axl.scatter(x, y, s=22, color=CONSEQ_COLORS[v["consequence"]], edgecolor="black", lw=0.3, zorder=3)
        axl.set_xlim(-0.01, 1.01)
        axl.set_ylim(-0.3, 1.1)
        axl.set_yticks([])
        axl.set_xticks([])
        axl.text(0, -0.28, "5'", fontsize=8, ha="center", va="top")
        axl.text(1, -0.28, "3'", fontsize=8, ha="center", va="top")
        axl.set_xlabel("{} gene, 5' to 3' (introns shortened)".format(g), fontsize=10, labelpad=12)
        for side in ("top", "right", "left", "bottom"):
            axl.spines[side].set_visible(False)
    handles = [Rectangle((0, 0), 1, 1, color=CONSEQ_COLORS[k]) for k in order]
    fig.legend(handles, order, loc="lower center", ncol=len(order), frameon=False, fontsize=10,
               bbox_to_anchor=(0.5, 0.0))
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=300)
    plt.close(fig)
    with open(out + ".tsv", "w") as fh:
        fh.write("gene\tmeasure\tkey\tvalue\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


# ------------------------------------------------------------------------------------------------ main

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    genes = args.genes.split(",")
    with open(args.sample_sheet) as fh:
        sheet = list(csv.DictReader(fh, delimiter="\t"))
    conds = list(dict.fromkeys(r["condition"] for r in sheet))
    samples = [r["sample_id"] for c in conds for r in sheet if r["condition"] == c]
    kits_of = {r["sample_id"]: r["condition"] for r in sheet}
    fasta = pysam.FastaFile(args.fasta)
    kept, skipped = read_variants(args.variants, set(genes))

    # one entry per distinct variant; n_listed counts how often it appears in the table
    by_key = {}
    for rec in kept:
        key = (rec["gene"], rec["hgvs"])
        if key in by_key:
            by_key[key]["n_listed"] += 1
        else:
            rec["n_listed"] = 1
            by_key[key] = rec
    variants, models = [], {}
    for (g, _), rec in by_key.items():
        if g not in models:
            models[g] = canonical_model(args.gtf, g)
        m = models[g]
        try:
            locate(rec, CdnaMap(m))
        except (ValueError, AttributeError) as e:
            skipped.append((rec, "c. position not on the canonical transcript ({})".format(e)))
            continue
        rec["chrom"] = m["chrom"]
        rec["ref_check"] = ref_check(rec, fasta, m["chrom"], m["strand"])
        rec["consequence"] = consequence(rec)
        rec["depth"], rec["base"], rec["junction"], rec["span"] = {}, {}, {}, {}
        k = exon_of(m, rec["anchor"][0])
        rec["exon_index"] = k
        rec["exon_number"] = (k + 1 if m["strand"] == "+" else len(m["exons"]) - k) if k is not None else 0
        for s in samples:
            b, j = depth(args.bam_pattern.format(gene=g, sample=s), m["chrom"], rec)
            rec["base"][s], rec["junction"][s], rec["depth"][s] = b, j, b + j
            rec["span"][s] = consequence_reads(args.bam_pattern.format(gene=g, sample=s), m["chrom"], m, k) \
                if k is not None else (0, 0, 0, 0)
        variants.append(rec)

    with open(os.path.join(args.outdir, "variant_coverage.tsv"), "w") as fh:
        fh.write("\t".join(["gene", "variant", "as_listed", "protein", "pathogenicity", "times_listed", "type",
                            "location", "chrom", "start", "end", "reference_check", "note"] +
                           ["{}_reads".format(s) for s in samples] +
                           ["{}_junction_reads".format(s) for s in samples] +
                           ["all_swabs_reads", "swabs_with_20_reads", "readout"] +
                           ["{}_at_variant_base".format(s) for s in samples]) + "\n")
        for v in sorted(variants, key=lambda v: (v["gene"], v["g_start"])):
            fh.write("\t".join(map(str, [
                v["gene"], v["hgvs"], v["given"], v["protein"], v["pathogenicity"], v["n_listed"], v["consequence"],
                "intronic/splice" if v["intronic"] else "exonic", v["chrom"], v["g_start"], v["g_end"],
                v["ref_check"], v.get("note", "")] + [v["depth"][s] for s in samples] +
                [v["junction"][s] for s in samples] +
                [sum(v["depth"].values()), sum(1 for s in samples if v["depth"][s] >= 20),
                 "junction" if v["intronic"] else "variant base"] + [v["base"][s] for s in samples])) + "\n")
    with open(os.path.join(args.outdir, "variants_skipped.tsv"), "w") as fh:
        fh.write("gene\tas_listed\treason\n")
        for rec, why in skipped:
            fh.write("{}\t{}\t{}\n".format(rec["gene"], rec["given"], why))

    for g in genes:
        if g not in models:
            continue
        m = models[g]
        lo, hi = m["exons"][0][0], m["exons"][-1][1]
        cov = np.zeros(hi - lo + 2)
        for s in samples:
            path = args.bam_pattern.format(gene=g, sample=s)
            if not os.path.exists(path):
                continue
            with pysam.AlignmentFile(path) as bam:
                for r in bam.fetch(m["chrom"], lo - 1, hi):
                    if r.is_unmapped or r.is_secondary or r.is_supplementary:
                        continue
                    for a, b in r.get_blocks():
                        a, b = max(a + 1, lo), min(b, hi)
                        if a <= b:
                            cov[a - lo] += 1
                            cov[b - lo + 1] -= 1
        cov = np.cumsum(cov)[:-1]
        gene_figure(g, m, [v for v in variants if v["gene"] == g], samples, kits_of, cov, lo,
                    os.path.join(args.outdir, "variant_coverage_{}".format(g)))
    summary_figure([g for g in genes if g in models], variants, samples, kits_of,
                   os.path.join(args.outdir, "variant_coverage_summary"))
    for r in readout_summary([g for g in genes if g in models], variants, samples,
                             os.path.join(args.outdir, "variant_readout_summary.tsv")):
        print("{} {}: {} variants; >= 20 reads in a swab at the variant base: {}; across the junction: {}".format(
            r[0], r[1], r[2], r[3], r[4]))
    types_figure([g for g in genes if g in models], variants, models, os.path.join(args.outdir, "variant_types"))
    # can the reads show the variant's splicing consequence? reads joining the exons around the variant's exon
    with open(os.path.join(args.outdir, "variant_consequence.tsv"), "w") as fh:
        fh.write("gene\tvariant\tlocation\texon_number\t" + "\t".join(
            "{0}_spanning\t{0}_with_exon\t{0}_skipping\t{0}_other".format(s) for s in samples) + "\n")
        for v in sorted(variants, key=lambda v: (v["gene"], v["g_start"])):
            fh.write("\t".join(map(str, [v["gene"], v["hgvs"], "intronic" if v["intronic"] else "exonic",
                                          v["exon_number"]] + [x for s in samples for x in v["span"][s]])) + "\n")
    with open(os.path.join(args.outdir, "variant_consequence_summary.tsv"), "w") as fh:
        fh.write("gene\tlocation\tvariants\tspanning_ge20_any_swab\tspanning_ge20_median_swab\t"
                 "pooled_inclusion_percent_median\n")
        for g in genes:
            for loc, intronic in (("exonic", False), ("intronic", True)):
                vs = [v for v in variants if v["gene"] == g and v["intronic"] == intronic]
                if not vs:
                    continue
                anyv = sum(1 for v in vs if max(v["span"][s][0] for s in samples) >= 20)
                med = float(np.median([sum(v["span"][s][0] >= 20 for v in vs) for s in samples]))
                incl = [sum(v["span"][s][1] for s in samples) / max(sum(v["span"][s][0] for s in samples), 1) * 100
                        for v in vs if sum(v["span"][s][0] for s in samples)]
                fh.write("{}\t{}\t{}\t{}\t{:g}\t{}\n".format(g, loc, len(vs), anyv, med,
                                                         "{:.1f}".format(np.median(incl)) if incl else "NA"))
                print("{} {}: {} variants; >= 20 reads joining the neighbouring exons in a swab: {}".format(
                    g, loc, len(vs), anyv))
    for g in genes:
        if g in models:
            consequence_figure(g, models[g], [v for v in variants if v["gene"] == g], samples,
                               os.path.join(args.outdir, "variant_consequence_{}".format(g)))
    for g in genes:
        vs = [v for v in variants if v["gene"] == g]
        if vs:
            print("{}: variants covered by >= 20 reads per swab: {}".format(g, ", ".join(
                "{} {}".format(sm, sum(v["depth"][sm] >= 20 for v in vs)) for sm in samples)))
    mism = [v for v in variants if v["ref_check"].startswith("MISMATCH")]
    for g in genes:
        vs = [v for v in variants if v["gene"] == g]
        if vs:
            print("{}: {} distinct variants; covered by >= 1 / >= 10 / >= 20 reads in at least one swab: {} / {} / {}".format(
                g, len(vs), *[sum(1 for v in vs if max(v["depth"].values()) >= t) for t in (1, 10, 20)]))
    print("skipped rows: {} (variants_skipped.tsv); reference check: {} match, {} mismatch, {} not checked".format(
        len(skipped), sum(v["ref_check"] == "match" for v in variants), len(mism),
        sum(v["ref_check"] == "not checked" for v in variants)))
    for v in mism:
        print("  reference mismatch: {} {} ({})".format(v["gene"], v["hgvs"], v["ref_check"]))


if __name__ == "__main__":
    main()
