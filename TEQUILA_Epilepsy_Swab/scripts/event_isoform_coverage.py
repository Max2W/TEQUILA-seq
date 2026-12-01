#!/usr/bin/env python3
"""Read coverage along the whole transcript for both isoforms of a cassette-exon event: the canonical transcript
(reads that skip the exon) and the annotated transcript that contains the exon (reads that include it).

For each event (the rank-1 event of <GENE>_events_drawn.tsv of step 10, or --event GENE:START-END):
  - transcripts: the canonical transcript (MANE Select) and the annotated transcript holding the exon, preferring
    the one whose introns are the canonical introns plus the exon's two (same exon chain), by its GTF ID
  - reads (primary alignments of the gene-filtered BAMs, all swabs): "with the exon" = a junction into or out of the
    exon; "skipping" = the junction from the upstream to the downstream exon, without a junction of the exon
  - per isoform, pooled over all swabs: coverage along the transcript (introns shortened), and how many reads reach
    the first and the last exon of that transcript (full length); reads with the exon are also drawn one per line
Outputs (--outdir): <GENE>_event<k>_isoform_coverage.{png,pdf} and <GENE>_event<k>_isoform_coverage.tsv (reads per
swab: with the exon, skipping, full length of each). No patient data.
"""
import argparse
import os
import sys

import numpy as np
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coverage_plot import bin_mean  # noqa: E402
from figure_style import IntronShrink, canonical_model, plt, read_sheet, save  # noqa: E402
from isoform_report import read_gtf_exons  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

RED, GREY, SLATE = "#C00000", "#708090", "#4D5B6A"
MAX_READ_LINES = 40


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gtf", required=True)
    p.add_argument("--sample-sheet", required=True)
    p.add_argument("--bam-pattern", required=True, help="with {gene} and {sample}")
    p.add_argument("--events-dir", help="step-10 deck folder with <GENE>_events_drawn.tsv")
    p.add_argument("--genes", help="comma-separated genes whose rank-1 event (from --events-dir) is drawn")
    p.add_argument("--event", action="append", default=[], help="GENE:START-END, the cassette exon (1-based)")
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def events_from_drawn(path):
    """(rank, start, end) of the cassette-exon events in a <GENE>_events_drawn.tsv."""
    out = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            if r.get("type") != "Cassette exon":
                continue
            a, b = r["event_id"].rsplit(":", 1)[1].split("-")
            out.append((int(r["rank"]), int(a), int(b)))
    return out


def introns(exons):
    return {(exons[i][1] + 1, exons[i + 1][0] - 1) for i in range(len(exons) - 1)}


def exon_transcript(ref, canon_exons, exon):
    """the annotated transcript holding the exon: the same exon chain as canonical + exon if one exists."""
    want = introns(sorted(list(canon_exons) + [exon]))
    hits = [(tid, t) for tid, t in ref.items() if exon in set(t["exons"])]
    if not hits:
        return None, None
    hits.sort(key=lambda h: (introns(h[1]["exons"]) != want, h[0]))
    return hits[0][0], hits[0][1]


def flanks(canon_exons, exon):
    a, b = exon
    up = max((e for e in canon_exons if e[1] < a), key=lambda e: e[1])
    down = min((e for e in canon_exons if e[0] > b), key=lambda e: e[0])
    return up, down


def classify_reads(bam_path, chrom, lo, hi, inc, skip):
    """reads of the gene with their aligned blocks (1-based, inclusive), as 'inc', 'skip' or None."""
    out = []
    if not os.path.exists(bam_path):
        return out
    with pysam.AlignmentFile(bam_path) as bam:
        if chrom not in bam.references:
            return out
        for r in bam.fetch(chrom, lo - 1, hi):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            pos, js = r.reference_start, set()
            for op, ln in r.cigartuples or ():
                if op == 3 and ln > 0:
                    js.add((pos + 1, pos + ln))
                if op in (0, 2, 3, 7, 8):
                    pos += ln
            kind = "inc" if js & inc else ("skip" if js & skip else None)
            blocks = [(s + 1, e) for s, e in r.get_blocks()]
            out.append((kind, blocks))
    return out


def full_length(blocks, exons):
    return blocks[0][0] <= exons[0][1] and blocks[-1][1] >= exons[-1][0]


def coverage_of(reads, lo, hi):
    n = hi - lo + 1
    d = np.zeros(n + 1, np.int64)
    for blocks in reads:
        for s, e in blocks:
            a, b = max(s, lo) - lo, min(e, hi) - lo + 1
            if a < b:
                d[a] += 1
                d[b] -= 1
    return np.cumsum(d)[:n].astype(float)


def draw_structure(ax, exons, shrink, alt, label, y=0.0):
    ax.plot([shrink(exons[0][0]), shrink(exons[-1][1] + 1)], [y, y], color="black", linewidth=0.7, zorder=1)
    for s, e in exons:
        red = alt is not None and (s, e) == tuple(alt)
        ax.add_patch(Rectangle((shrink(s), y - 0.3), max(shrink(e + 1) - shrink(s), 0.002), 0.6,
                               facecolor=RED if red else GREY, edgecolor=RED if red else "black", linewidth=0.4,
                               zorder=3 if red else 2))
    ax.text(0.0, y + 0.42, label, fontsize=10, ha="left", va="bottom", transform=ax.get_yaxis_transform())


def figure(gene, chrom, strand, canon, alt_id, alt_exons, exon, reads, n_full, out_path, names, n_swabs):
    lo = min(canon["exons"][0][0], alt_exons[0][0])
    hi = max(canon["exons"][-1][1], alt_exons[-1][1])
    shrink = IntronShrink(list(canon["exons"]) + list(alt_exons), intron_fraction=0.35)
    pos = np.arange(lo, hi + 1)
    x = shrink(pos)
    xs = (x - x.min()) / (x.max() - x.min())
    bins = 700
    fig = plt.figure(figsize=(12.3, 6.4))
    tracks = [("struct", 0.55), ("cov", 1.35), ("struct", 0.55), ("cov", 1.15), ("reads", 1.6)]
    total_h = sum(h for _, h in tracks) + 0.25 * len(tracks)
    y = 0.93
    axes = []
    for kind, h in tracks:
        hh = h / total_h * 0.86
        ax = fig.add_axes([0.1, y - hh, 0.86, hh])
        axes.append(ax)
        y -= hh + 0.25 / total_h * 0.86
    flip = strand == "-"
    canon_label = "{}  (canonical, MANE Select): {} exons, {:,} nt".format(
        names(canon["tx_id"]), len(canon["exons"]), sum(e - s + 1 for s, e in canon["exons"]))
    alt_label = "{}  (with the {}-nt exon): {} exons, {:,} nt".format(
        names(alt_id), exon[1] - exon[0] + 1, len(alt_exons), sum(e - s + 1 for s, e in alt_exons))
    for ax, ex, lab, al in ((axes[0], canon["exons"], canon_label, None), (axes[2], alt_exons, alt_label, exon)):
        draw_structure(ax, ex, shrink, al, lab)
        ax.set_ylim(-0.6, 1.2)
        ax.axis("off")
    for ax, kind, color in ((axes[1], "skip", SLATE), (axes[3], "inc", RED)):
        rr = [b for k, b in reads if k == kind]
        cov = coverage_of(rr, lo, hi)
        xb = (np.arange(bins) + 0.5) / bins
        yb = bin_mean(xs, cov, bins)
        ax.fill_between(xb * (x.max() - x.min()) + x.min(), 0, yb, color=color, linewidth=0, step="mid")
        name = "skip the exon" if kind == "skip" else "include the exon"
        ax.set_ylabel("Reads", fontsize=10)
        ax.text(0.0, 1.02, "Reads that {} (all {} swabs): {}; reaching the first and last exon: {}".format(
            name, n_swabs, len(rr), n_full[kind]), transform=ax.transAxes, fontsize=10, va="bottom")
        ax.set_ylim(0, max(1.0, float(np.nanmax(yb)) * 1.1 if len(rr) else 1.0))
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.set_xticks([])
    ax = axes[4]
    inc_reads = [b for k, b in reads if k == "inc"][:MAX_READ_LINES]
    for i, blocks in enumerate(inc_reads):
        ax.plot([shrink(blocks[0][0]), shrink(blocks[-1][1])], [i, i], color="#BBBBBB", linewidth=0.5, zorder=1)
        for s, e in blocks:
            ax.plot([shrink(s), shrink(e)], [i, i], color=RED, linewidth=2.2, solid_capstyle="butt", zorder=2)
    ax.set_ylim(len(inc_reads) - 0.5 if inc_reads else 1, -0.8)
    ax.axis("off")
    ax.text(0.0, 1.0, "Each read that includes the exon, one per line (thick: aligned; thin: spliced gap)",
            transform=ax.transAxes, fontsize=10, va="bottom")
    for a in axes:
        a.set_xlim(-0.01, 1.01)
        if flip:
            a.invert_xaxis()
    fig.text(0.1, 0.975, "{} {}: {}:{:,}-{:,}; 5' to 3' along the transcript ({} strand), introns shortened".format(
        gene, "cassette exon", chrom, exon[0], exon[1], strand), fontsize=11, va="top")
    save(fig, out_path)


def main():
    a = parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    samples = [r["sample_id"] for r in read_sheet(a.sample_sheet)]
    todo = []
    for item in a.event:
        g, rng = item.split(":")
        s, e = rng.split("-")
        todo.append((g, 1, int(s), int(e)))
    if a.genes:
        if not a.events_dir:
            sys.exit("--genes needs --events-dir")
        for g in a.genes.split(","):
            path = os.path.join(a.events_dir, "{}_events_drawn.tsv".format(g))
            if not os.path.exists(path):
                sys.exit("missing {} (run 10_slides.sh first)".format(path))
            ev = events_from_drawn(path)
            if ev:
                todo.append((g,) + ev[0])
            else:
                print("{}: no cassette-exon event drawn, skipped".format(g))
    if not todo:
        sys.exit("no event: give --event or --genes with --events-dir")
    for gene, rank, s, e in todo:
        exon = (s, e)
        canon = canonical_model(a.gtf, gene)
        chrom, strand = canon["chrom"], canon["strand"]
        ref = read_gtf_exons(a.gtf, keep=lambda f, at, g=gene: at.get("gene_name") == g)
        alt_id, alt = exon_transcript(ref, canon["exons"], exon)
        if alt is None:
            sys.exit("{}: no annotated transcript holds {}:{}-{}".format(gene, chrom, s, e))
        up, down = flanks(canon["exons"], exon)
        inc = {(up[1] + 1, s - 1), (e + 1, down[0] - 1)}
        skip = {(up[1] + 1, down[0] - 1)}
        lo, hi = min(canon["exons"][0][0], alt["exons"][0][0]), max(canon["exons"][-1][1], alt["exons"][-1][1])
        rows, pooled = [], []
        n_full = {"inc": 0, "skip": 0}
        for smp in samples:
            rr = classify_reads(a.bam_pattern.format(gene=gene, sample=smp), chrom, lo, hi, inc, skip)
            rr = [(k, b) for k, b in rr if k]
            pooled += rr
            fi = sum(1 for k, b in rr if k == "inc" and full_length(b, alt["exons"]))
            fs = sum(1 for k, b in rr if k == "skip" and full_length(b, canon["exons"]))
            n_full["inc"] += fi
            n_full["skip"] += fs
            rows.append([smp, sum(1 for k, _ in rr if k == "inc"), fi, sum(1 for k, _ in rr if k == "skip"), fs])
        name = "{}_event{}_isoform_coverage".format(gene, rank)
        with open(os.path.join(a.outdir, name + ".tsv"), "w") as fh:
            fh.write("# {} exon {}:{}-{}; canonical {}; with the exon {} ({} exons, same exon chain as canonical + "
                     "exon: {})\n".format(gene, chrom, s, e, canon["tx_id"], alt_id, len(alt["exons"]),
                                          introns(alt["exons"]) == introns(sorted(canon["exons"] + [exon]))))
            fh.write("sample_id\treads_with_exon\tfull_length_with_exon\treads_skipping\tfull_length_skipping\n")
            for r in rows + [["all", sum(r[1] for r in rows), sum(r[2] for r in rows), sum(r[3] for r in rows),
                              sum(r[4] for r in rows)]]:
                fh.write("\t".join(map(str, r)) + "\n")
        def names(tid, ref=ref):
            tn = ref.get(tid, {}).get("attrs", {}).get("transcript_name")
            return "{} ({})".format(tn, tid) if tn else tid
        figure(gene, chrom, strand, canon, alt_id, alt["exons"], exon, pooled, n_full, os.path.join(a.outdir, name),
               names, len(samples))
        print("{}: {} with the exon ({} full length), {} skipping ({} full length); exon transcript {} -> {}".format(
            gene, sum(r[1] for r in rows), n_full["inc"], sum(r[3] for r in rows), n_full["skip"], alt_id, name))


if __name__ == "__main__":
    main()
