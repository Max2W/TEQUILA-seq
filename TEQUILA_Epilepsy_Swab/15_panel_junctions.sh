#!/bin/bash
# Full path: confirm the reads of every panel gene against the gene's annotated exon junctions, and sort the reads
# without a junction (inside one exon, across an exon-intron boundary, intronic). Answers two open questions of the
# swab deck: are low exon-joining read counts (SCN1A, KCNQ2) real RNA of the gene, and what is the background?
#   scripts/panel_junction_counts.py -> ${QC_DIR}/expression/panel_junction_counts.tsv, panel_junction_summary.tsv,
#     supporting_read_lengths.tsv, supporting_read_length_summary.tsv, supporting_read_lengths.png (length of the
#     supporting reads, i.e. reads with an annotated junction: all panel genes and each target gene, per swab)
# These files (read counts and lengths per swab, no patient data) are copied to ${PROJECT_DIR}/deck_share_junctions/.
# Reads the genome-wide BAMs of 07_qc_full.sh at the 634 panel genes: submitted as a job (8 CPUs).
# Usage: bash 15_panel_junctions.sh
set -euo pipefail

_D="${TEQ_ANALYSIS_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${_D}/lib.sh"

preflight() {
  compgen -G "${QC_DIR}/bam/*.bam" >/dev/null || { echo "no ${QC_DIR}/bam/*.bam: run 07_qc_full.sh first" >&2; exit 1; }
  [[ -s "${ANALYSIS_DIR}/panel_genes.txt" ]] || { echo "missing ${ANALYSIS_DIR}/panel_genes.txt" >&2; exit 1; }
}
if [[ -z "${AFTER:-}" ]]; then preflight; fi

if submit_self epi_panel_junc 8 32G 04:00:00 "${_D}/15_panel_junctions.sh" "$@"; then
  exit 0
fi
preflight

activate_env "${ANALYSIS_ENV}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
genes_csv="$(IFS=,; echo "${TARGET_GENES[*]}")"
python "${ANALYSIS_DIR}/scripts/panel_junction_counts.py" --bam-pattern "${QC_DIR}/bam/{sample}.bam" \
  --sample-sheet "${SAMPLE_SHEET}" --gtf "${REF_DIR}/${GTF_NAME}" --panel "${ANALYSIS_DIR}/panel_genes.txt" \
  --length-genes "${genes_csv}" --threads "${THREADS}" --outdir "${QC_DIR}/expression"

share="${PROJECT_DIR}/deck_share_junctions"
rm -rf "${share}"
mkdir -p "${share}"
cp "${QC_DIR}/expression/panel_junction_counts.tsv" "${QC_DIR}/expression/panel_junction_summary.tsv" \
   "${QC_DIR}/expression/supporting_read_lengths.tsv" "${QC_DIR}/expression/supporting_read_length_summary.tsv" \
   "${QC_DIR}/expression/supporting_read_lengths.png" "${share}/"
echo "[panel junctions] done; files to share (no patient data):"
ls -l "${share}"
