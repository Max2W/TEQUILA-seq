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
Outputs (--outdir): panel_junction_counts.tsv (gene, sample and the columns above) and
panel_junction_summary.tsv (per sample totals). Read counts and annotation only; no patient data.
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
_GENES = None


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bam-pattern", required=True, help="path with {sample}")
    p.add_argument("--sample-sheet", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--panel", required=True, help="panel gene symbols, one per line (# comments allowed)")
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
                        else:
                            c["other_gap_reads"] += 1
                    else:
                        c[classify([(a + 1, b) for a, b in r.get_blocks()], rec["exons"])] += 1
            canon = rec["canon"] or []
            c["canonical_junctions"] = len(canon)
            c["canonical_junctions_ge1"] = sum(1 for j in canon if jc[j] >= 1)
            c["canonical_junctions_ge5"] = sum(1 for j in canon if jc[j] >= 5)
            out[g] = [c[k] for k in COLS]
    return sample, out


def init(genes):
    global _GENES
    _GENES = genes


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
    with Pool(min(a.threads, len(jobs)), initializer=init, initargs=(genes,)) as pool:
        res = dict(pool.map(count, jobs))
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
