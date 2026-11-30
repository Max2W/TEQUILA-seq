#!/usr/bin/env python3
"""Figures for the background slides of the swab talk ("why read epilepsy-gene RNA from a swab?").

  lit_testing   share of people with epilepsy given a genetic diagnosis, by test (gene panel, exome, genome)
  lit_rnaseq    extra diagnoses from RNA sequencing after uninformative DNA testing, by study, coloured by tissue
  lit_tissue    disease genes expressed in blood and fibroblasts; neuromuscular panel genes in muscle and blood

Input: public_data/background_literature.tsv (every number with its source and a quote). Outputs (--outdir):
lit_testing, lit_rnaseq, lit_tissue (.pdf, .png).
"""
import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.linewidth": 0.8,
    "pdf.fonttype": 42, "savefig.facecolor": "white"})
CLINICAL = "#708090"
TISSUE_COLORS = {"Muscle": "#B2182B", "Fibroblasts": "#EC7B02", "Blood": "#3188BD",
                 "Blood or fibroblasts": "#8E7CC3"}


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def classic(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def save(fig, out):
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=300)
    plt.close(fig)


def literature(lit_tsv, outdir):
    rows = read_tsv(lit_tsv)
    yld = [r for r in rows if r["figure"] == "testing"]
    rna = [r for r in rows if r["figure"] == "rna"]
    if yld:
        fig, ax = plt.subplots(figsize=(5.2, 4.2))
        fig.subplots_adjust(left=0.16, right=0.97, top=0.9, bottom=0.14)
        x = np.arange(len(yld))
        v = [float(r["value"]) for r in yld]
        ax.bar(x, v, width=0.6, color=CLINICAL)
        for xi, vi in zip(x, v):
            ax.text(xi, vi + 1.5, "{:.0f}%".format(vi), ha="center", va="bottom", fontsize=11)
        ax.set_xticks(x)
        ax.set_xticklabels([r["label"] for r in yld], fontsize=10)
        ax.set_ylim(0, 100)
        ax.set_ylabel("People with epilepsy given a genetic diagnosis (%)")
        classic(ax)
        save(fig, os.path.join(outdir, "lit_testing"))
    if rna:
        fig, ax = plt.subplots(figsize=(7.4, 4.4))
        fig.subplots_adjust(left=0.1, right=0.98, top=0.9, bottom=0.2)
        x = np.arange(len(rna))
        v = [float(r["value"]) for r in rna]
        ax.bar(x, v, width=0.65, color=[TISSUE_COLORS.get(r["tissue"], CLINICAL) for r in rna])
        for xi, r, vi in zip(x, rna, v):
            ax.text(xi, vi + 0.8, "{:g}%\nn = {}".format(vi, r["n"]), ha="center", va="bottom", fontsize=9)
        ax.set_xticks(x)
        ax.set_xticklabels([r["label"].replace("Yepez", "Y\u00e9pez").replace("Fresard", "Fr\u00e9sard")
                            for r in rna], rotation=25, ha="right", rotation_mode="anchor", fontsize=9.5)
        ax.set_ylim(0, max(v) * 1.35)
        ax.set_ylabel("Extra diagnoses from RNA-seq (%)")
        seen = list(dict.fromkeys(r["tissue"] for r in rna))
        ax.legend([plt.Rectangle((0, 0), 1, 1, color=TISSUE_COLORS.get(t, CLINICAL)) for t in seen], seen,
                  frameon=False, fontsize=9, loc="upper right", title="Tissue sequenced", title_fontsize=9)
        classic(ax)
        save(fig, os.path.join(outdir, "lit_rnaseq"))
    tissue(rows, outdir)


def tissue(rows, outdir):
    """(a) share of disease genes expressed in blood and fibroblasts; (b) neuromuscular panel genes in muscle vs
    blood: each panel from one study, so the gene sets differ between panels."""
    a = [r for r in rows if r["figure"] == "tissue"]
    b = [r for r in rows if r["figure"] == "tissue2"]
    if not a and not b:
        return
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.4))
    fig.subplots_adjust(left=0.11, right=0.98, top=0.82, bottom=0.14, wspace=0.45)
    for ax, rr, ttl in ((axes[0], a, "a  Disease genes (OMIM)\n    expressed in the tissue"),
                        (axes[1], b, "b  Neuromuscular panel genes\n    expressed (> 1 RPKM)")):
        x = np.arange(len(rr))
        v = [float(r["value"]) for r in rr]
        ax.bar(x, v, width=0.6, color=[TISSUE_COLORS.get(r["tissue"], CLINICAL) for r in rr])
        for xi, vi, r in zip(x, v, rr):
            approx = "~" if "around" in r.get("quote", "") else ""   # the source gives an approximate value
            ax.text(xi, vi + 1.5, approx + ("{:g}%".format(vi) if vi % 1 else "{:.0f}%".format(vi)), ha="center",
                    va="bottom", fontsize=10)
        ax.set_xticks(x)
        ax.set_xticklabels([r["label"].replace("Cultured fibroblasts", "Cultured\nfibroblasts") for r in rr],
                           fontsize=9.5)
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of genes")
        ax.set_title(ttl, loc="left", fontsize=10, fontweight="bold")
        classic(ax)
    save(fig, os.path.join(outdir, "lit_tissue"))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--literature", help="public_data/background_literature.tsv")
    p.add_argument("--outdir", required=True)
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    if a.literature:
        literature(a.literature, a.outdir)
    print("background figures -> {}".format(a.outdir))


if __name__ == "__main__":
    main()
