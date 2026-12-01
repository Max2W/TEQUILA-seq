#!/usr/bin/env python3
"""Per panel gene and swab: reads confirmed by an annotated exon junction, and what the other reads are.

gene_counts_spliced.tsv counts a read for a gene when its alignment has any intron >= 30 nt and its midpoint lies in
the gene. For genes the tissue hardly expresses this can count reads of an overlapping gene or a wrong alignment gap.
This script checks every read overlapping a panel gene against the gene's own annotation (genome-wide BAMs of the
full path, primary alignments):
  annotated_junction_reads   the read contains at least one intron of an annotated transcript of this gene (exact
                             coordinates): mature RNA of this gene
  other_gap_reads            an alignment gap >= 30 nt, but none matches an annotated intron of the gene
  within_exon_reads          no gap; the read lies inside one exon (+/- 5 nt): a fragment of mature RNA or of DNA
  exon_intron_reads          no gap; the read covers an exon and >= 20 nt of the neighbouring intron: unspliced RNA or
                             DNA
  intronic_reads             no gap; the read touches no exon
and, for the canonical transcript (MANE Select, else Ensembl canonical), how many of its junctions are read:
  canonical_junctions, canonical_junctions_ge1, canonical_junctions_ge5 (junctions with >= 1 / >= 5 reads)
Read length of the supporting reads (reads with an annotated junction): for all panel genes together and for each
--length-genes gene, per swab, in 50-nt bins.
Outputs (--outdir): panel_junction_counts.tsv (gene, sample and the columns above), panel_junction_summary.tsv (per
sample totals), supporting_read_lengths.tsv (set, sample, bin start, reads), supporting_read_length_summary.tsv
(reads, quartiles, share of reads >= 1 kb) and supporting_read_lengths.png. Read counts and annotation only; no
patient data.
"""
import argparse
import csv
import os
import re
from collections import Counter, defaultdict
from multiprocessing import Pool

import pysam

ATTR = re.compile(r'(\S+) "([^"]*)"')
ALIASES = {"SPATA5": "AFG2A"}
COLS = ["annotated_junction_reads", "other_gap_reads", "within_exon_reads", "exon_intron_reads", "intronic_reads",
        "canonical_junctions", "canonical_junctions_ge1", "canonical_junctions_ge5"]
LBIN = 50
_GENES = None
_LENGTH_GENES = ()


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bam-pattern", required=True, help="path with {sample}")
    p.add_argument("--sample-sheet", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--panel", required=True, help="panel gene symbols, one per line (# comments allowed)")
    p.add_argument("--length-genes", default="", help="comma-separated genes with their own read-length histogram")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def load_genes(gtf, panel):
    """gene -> chrom, start, end (1-based), merged exons, introns of every transcript, canonical introns."""
    want = set(panel)
    tx = defaultdict(lambda: {"exons": [], "mane": False, "canon": False})
    where = {}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("exon", "transcript"):
                continue
            a = dict(ATTR.findall(f[8]))
            g = a.get("gene_name")
            if g not in want:
                continue
            key = (g, a["transcript_id"])
            where[g] = f[0]
            if f[2] == "exon":
                tx[key]["exons"].append((int(f[3]), int(f[4])))
            else:
                tx[key]["mane"] = "MANE_Select" in f[8]
                tx[key]["canon"] = "Ensembl_canonical" in f[8]
    genes = {}
    for (g, tid), t in tx.items():
        ex = sorted(t["exons"])
        if not ex:
            continue
        rec = genes.setdefault(g, {"chrom": where[g], "exons": [], "introns": set(), "canon": None, "rank": 9})
        rec["exons"] += ex
        intr = [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]
        rec["introns"].update(intr)
        rank = 0 if t["mane"] else (1 if t["canon"] else 2)
        if rank < rec["rank"]:
            rec["rank"], rec["canon"] = rank, intr
    for g, rec in genes.items():
        rec["exons"] = merge(rec["exons"])
        rec["start"], rec["end"] = rec["exons"][0][0], rec["exons"][-1][1]
        if rec["rank"] == 2:
            rec["canon"] = []
    return genes


def classify(blocks, exons):
    """a read without a gap: 'within_exon', 'exon_intron' or 'intronic' (blocks and exons 1-based, inclusive)."""
    s, e = blocks[0][0], blocks[-1][1]
    touched = [(a, b) for a, b in exons if a <= e and s <= b]
    if not touched:
        return "intronic_reads"
    if len(touched) == 1 and s >= touched[0][0] - 5 and e <= touched[0][1] + 5:
        return "within_exon_reads"
    covered = sum(min(e, b) - max(s, a) + 1 for a, b in touched)
    return "exon_intron_reads" if (e - s + 1) - covered >= 20 else "within_exon_reads"


def count(job):
    sample, path = job
    out = {}
    lengths = {"All panel genes": Counter()}
    lengths.update({g: Counter() for g in _LENGTH_GENES})
    with pysam.AlignmentFile(path) as bam:
        refs = set(bam.references)
        for g, rec in _GENES.items():
            c = Counter()
            jc = Counter()
            if rec["chrom"] in refs:
                for r in bam.fetch(rec["chrom"], rec["start"] - 1, rec["end"]):
                    if r.is_unmapped or r.is_secondary or r.is_supplementary:
                        continue
                    pos, js = r.reference_start, []
                    for op, ln in r.cigartuples or ():
                        if op == 3 and ln >= 30:
                            js.append((pos + 1, pos + ln))
                        if op in (0, 2, 3, 7, 8):
                            pos += ln
                    if js:
                        hit = [j for j in js if j in rec["introns"]]
                        if hit:
                            c["annotated_junction_reads"] += 1
                            for j in hit:
                                jc[j] += 1
                            b = (r.infer_read_length() or r.query_length or 0) // LBIN * LBIN
                            lengths["All panel genes"][b] += 1
                            if g in lengths:
                                lengths[g][b] += 1
                        else:
                            c["other_gap_reads"] += 1
                    else:
                        c[classify([(a + 1, b) for a, b in r.get_blocks()], rec["exons"])] += 1
            canon = rec["canon"] or []
            c["canonical_junctions"] = len(canon)
            c["canonical_junctions_ge1"] = sum(1 for j in canon if jc[j] >= 1)
            c["canonical_junctions_ge5"] = sum(1 for j in canon if jc[j] >= 5)
            out[g] = [c[k] for k in COLS]
    return sample, (out, lengths)


def quantile(hist, q):
    """value at quantile q of a {bin start: count} histogram (bin midpoint)."""
    n = sum(hist.values())
    if not n:
        return float("nan")
    acc = 0
    for b in sorted(hist):
        acc += hist[b]
        if acc >= q * n:
            return b + LBIN / 2
    return max(hist) + LBIN / 2


def length_figure(lengths, samples, sets, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans",
                                                                           "DejaVu Sans"], "font.size": 11})
    fig, axes = plt.subplots(1, len(sets), figsize=(4.3 * len(sets), 4.2), squeeze=False)
    fig.subplots_adjust(wspace=0.3)
    kits = list(dict.fromkeys(s.split("_")[0] for s in samples))
    colors = {k: c for k, c in zip(kits, ["#3188BD", "#EC7B02", "#57B45B", "#8C6BB1"])}
    for ax, name in zip(axes[0], sets):
        top = 0
        for i, s in enumerate(samples):
            h = lengths[s][name]
            n = sum(h.values())
            if not n:
                ax.text(i, 0, "0", ha="center", va="bottom", fontsize=9)
                continue
            q = [quantile(h, x) for x in (0.1, 0.25, 0.5, 0.75, 0.9)]
            col = colors[s.split("_")[0]]
            ax.plot([i, i], [q[0], q[4]], color="black", lw=0.8)
            ax.add_patch(plt.Rectangle((i - 0.32, q[1]), 0.64, q[3] - q[1], facecolor=col, edgecolor="black", lw=0.7))
            ax.plot([i - 0.32, i + 0.32], [q[2], q[2]], color="black", lw=1.4)
            ax.text(i, q[4] + 30, "{:.0f}\nn={:,}".format(q[2], n), ha="center", va="bottom", fontsize=8.5)
            top = max(top, q[4])
        ax.set_xticks(range(len(samples)))
        ax.set_xticklabels([s.replace("_", " ") for s in samples], rotation=35, ha="right", rotation_mode="anchor")
        ax.set_xlim(-0.6, len(samples) - 0.4)
        ax.set_ylim(0, max(top * 1.25, 500))
        ax.set_ylabel("Length of supporting reads (nt)")
        ax.set_title(name, loc="left", fontsize=12, fontweight="bold",
                     fontstyle="normal" if name == "All panel genes" else "italic")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def init(genes, length_genes=()):
    global _GENES, _LENGTH_GENES
    _GENES, _LENGTH_GENES = genes, tuple(length_genes)


def main():
    a = parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    with open(a.panel) as fh:
        panel = [ALIASES.get(x, x) for x in (l.split("#")[0].strip() for l in fh) if x]
    with open(a.sample_sheet) as fh:
        samples = [r["sample_id"] for r in csv.DictReader(fh, delimiter="\t")]
    jobs = [(s, a.bam_pattern.format(sample=s)) for s in samples if os.path.exists(a.bam_pattern.format(sample=s))]
    if not jobs:
        raise SystemExit("no BAM found for " + a.bam_pattern)
    genes = load_genes(a.gtf, panel)
    missing = sorted(set(panel) - set(genes))
    if missing:
        print("panel genes not in the GTF: " + ", ".join(missing))
    length_genes = [g for g in a.length_genes.split(",") if g in genes]
    with Pool(min(a.threads, len(jobs)), initializer=init, initargs=(genes, length_genes)) as pool:
        both = dict(pool.map(count, jobs))
    res = {s: v[0] for s, v in both.items()}
    lengths = {s: v[1] for s, v in both.items()}
    sets = ["All panel genes"] + length_genes
    with open(os.path.join(a.outdir, "supporting_read_lengths.tsv"), "w") as fh:
        fh.write("set\tsample_id\tlength_bin_start\treads\n")
        for name in sets:
            for s, _ in jobs:
                for b in sorted(lengths[s][name]):
                    fh.write("{}\t{}\t{}\t{}\n".format(name, s, b, lengths[s][name][b]))
    with open(os.path.join(a.outdir, "supporting_read_length_summary.tsv"), "w") as fh:
        fh.write("set\tsample_id\treads\tq10\tq25\tmedian\tq75\tq90\tpercent_ge_1kb\n")
        for name in sets:
            for s, _ in jobs:
                h = lengths[s][name]
                n = sum(h.values())
                kb = sum(v for b, v in h.items() if b >= 1000)
                fh.write("\t".join([name, s, str(n)] + ["{:.0f}".format(quantile(h, x)) if n else "NA" for x in
                                                        (0.1, 0.25, 0.5, 0.75, 0.9)] +
                                   ["{:.1f}".format(kb / n * 100) if n else "NA"]) + "\n")
    length_figure(lengths, [s for s, _ in jobs], sets, os.path.join(a.outdir, "supporting_read_lengths.png"))
    with open(os.path.join(a.outdir, "panel_junction_counts.tsv"), "w") as fh:
        fh.write("gene\tsample_id\t" + "\t".join(COLS) + "\n")
        for g in sorted(genes):
            for s, _ in jobs:
                fh.write("\t".join([g, s] + [str(v) for v in res[s][g]]) + "\n")
    with open(os.path.join(a.outdir, "panel_junction_summary.tsv"), "w") as fh:
        fh.write("sample_id\tpanel_genes\tgenes_ge20_annotated_junction_reads\t" + "\t".join(COLS[:5]) + "\n")
        for s, _ in jobs:
            tot = [sum(res[s][g][k] for g in genes) for k in range(5)]
            ge20 = sum(1 for g in genes if res[s][g][0] >= 20)
            fh.write("\t".join([s, str(len(genes)), str(ge20)] + [str(v) for v in tot]) + "\n")
    print("panel junction counts -> {} ({} genes, {} samples)".format(a.outdir, len(genes), len(jobs)))


if __name__ == "__main__":
    main()
