#!/usr/bin/env python3
"""Figures for the background slides of the swab talk ("why read epilepsy-gene RNA from a swab?").

Input: public_data/background_literature.tsv, one row per bar with its value, source and a quote. Rows with the same
figure form one figure; rows with the same panel form one panel, titled with the panel's source. Every bar carries
its exact value. Outputs (--outdir): lit_<figure>.{pdf,png} for each figure in the table (testing, vus, rna, tissue).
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
STACKED = {"vus"}
PANEL_YLABEL = {("vus", "a"): "People (%)", ("vus", "b"): "People (%)", ("vus", "c"): "Variants (%)",
                ("rna", "a"): "Diagnosed by RNA sequencing (%)"}
XLABEL = {("testing", "b"): "Age at first seizure"}
WSPACE = {"testing": 0.22}
BARW = {"testing": 0.82}     # wider bars, smaller gaps between them   # two related panels: close together, so they use the middle of the slide
YLABEL = {"testing": "Genetic diagnosis (%)", "rna": "Extra diagnoses (%)",
          "tissue": "% of genes expressed"}


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def fmt(v):
    return "{:g}%".format(v)


def draw(rows, fig_name, outdir):
    panels = list(dict.fromkeys(r["panel"] for r in rows))
    # shares of one whole (the parts of one group of people or variants) are drawn as one stacked bar; separate
    # groups (e.g. yields of different tests in different studies) are separate bars even if they add up to 100
    stacked = {p: fig_name in STACKED for p in panels}
    widths = [1.6 if stacked[p] else len([r for r in rows if r["panel"] == p]) for p in panels]
    fig, axes = plt.subplots(1, len(panels), figsize=(max(5.0, 1.15 * sum(widths) + 1.6 * len(panels)), 4.6),
                             gridspec_kw={"width_ratios": widths}, squeeze=False)
    fig.subplots_adjust(left=0.08, right=0.98, top=0.82, bottom=0.27, wspace=WSPACE.get(fig_name, 0.55))
    for ax, p in zip(axes[0], panels):
        rr = [r for r in rows if r["panel"] == p]
        if stacked[p]:
            bottom = 0
            for r in rr:
                v = float(r["value"])
                ax.bar(0, v, bottom=bottom, width=0.55, color=r["color"])
                ax.text(0.33, bottom + v / 2, "{}  {}".format(fmt(v), r["label"]), va="center", fontsize=9.5)
                bottom += v
            ax.set_xlim(-0.45, 1.9)
            ax.set_xticks([])
        else:
            x = np.arange(len(rr))
            v = [float(r["value"]) for r in rr]
            ax.bar(x, v, width=BARW.get(fig_name, 0.62), color=[r["color"] for r in rr])
            for xi, r, vi in zip(x, rr, v):
                lab = fmt(vi) + ("\n" + r["barlabel"] if r.get("barlabel", "").strip() else "")
                ax.text(xi, vi + 1.5, lab, ha="center", va="bottom", fontsize=9)
            ax.set_xticks(x)
            ax.set_xticklabels([r["label"].replace("\\n", "\n") for r in rr], fontsize=8.5,
                               rotation=0 if len(rr) <= 4 else 30, ha="center" if len(rr) <= 4 else "right",
                               rotation_mode="anchor")
        ax.set_ylim(0, 100 if fig_name != "rna" else 50)
        ax.set_ylabel(PANEL_YLABEL.get((fig_name, p), YLABEL.get(fig_name, "%")))
        if (fig_name, p) in XLABEL:
            ax.set_xlabel(XLABEL[(fig_name, p)], fontsize=10)
        t = rr[0]["panel_title"]
        if t:
            ax.set_title("\n".join(_wrap(t, 44)), loc="left", fontsize=10, fontweight="bold")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.savefig(os.path.join(outdir, "lit_{}.pdf".format(fig_name)), bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "lit_{}.png".format(fig_name)), dpi=300, bbox_inches="tight")
    plt.close(fig)


def _wrap(text, width):
    out, line = [], ""
    for w in text.split():
        if line and len(line) + 1 + len(w) > width:
            out.append(line)
            line = w
        else:
            line = (line + " " + w).strip()
    return out + [line]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--literature", required=True, help="public_data/background_literature.tsv")
    p.add_argument("--outdir", required=True)
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows = read_tsv(a.literature)
    for f in dict.fromkeys(r["figure"] for r in rows):
        draw([r for r in rows if r["figure"] == f], f, a.outdir)
    print("background figures -> {}".format(a.outdir))


if __name__ == "__main__":
    main()
