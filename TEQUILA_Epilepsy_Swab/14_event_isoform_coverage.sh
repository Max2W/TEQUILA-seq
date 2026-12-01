#!/bin/bash
# Read coverage along the whole transcript for both isoforms of the splicing event shown in the deck (rank-1 event of
# each target gene in results/figures/deck/<GENE>_events_drawn.tsv): the canonical transcript (reads skipping the
# exon) and the annotated transcript holding the exon (reads including it), with transcript IDs.
#   scripts/event_isoform_coverage.py -> ${RESULTS_DIR}/figures/deck/isoform_coverage/<GENE>_event1_isoform_coverage.{png,pdf,tsv}
# The four output files (png + tsv per gene) are copied to ${PROJECT_DIR}/deck_share_isoform/ for sharing: they hold
# read counts and transcript structures only, no patient data.
# Light work (minutes, gene-filtered BAMs of step 09): submitted as a small job; LOCAL=1 runs it in this shell.
# Run after 10_slides.sh. Usage: bash 14_event_isoform_coverage.sh
set -euo pipefail

_D="${TEQ_ANALYSIS_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${_D}/lib.sh"

DECK="${RESULTS_DIR}/figures/deck"
preflight() {
  for gene in "${TARGET_GENES[@]}"; do
    [[ -s "${DECK}/${gene}_events_drawn.tsv" ]] || {
      echo "missing ${DECK}/${gene}_events_drawn.tsv: run 10_slides.sh first" >&2; exit 1; }
    compgen -G "${FAST_DIR}/bam_filtered/${gene}/*.bam" >/dev/null || {
      echo "no gene-filtered BAMs in ${FAST_DIR}/bam_filtered/${gene}: run 09_gene_figures.sh first" >&2; exit 1; }
  done
}
if [[ -z "${AFTER:-}" ]]; then preflight; fi

if submit_self epi_iso_cov 1 8G 01:00:00 "${_D}/14_event_isoform_coverage.sh" "$@"; then
  exit 0
fi
preflight

activate_env "${ANALYSIS_ENV}"
genes_csv="$(IFS=,; echo "${TARGET_GENES[*]}")"
out="${DECK}/isoform_coverage"
python "${ANALYSIS_DIR}/scripts/event_isoform_coverage.py" --gtf "${REF_DIR}/${GTF_NAME}" \
  --sample-sheet "${SAMPLE_SHEET}" --bam-pattern "${FAST_DIR}/bam_filtered/{gene}/{sample}.bam" \
  --events-dir "${DECK}" --genes "${genes_csv}" --outdir "${out}"

share="${PROJECT_DIR}/deck_share_isoform"
rm -rf "${share}"
mkdir -p "${share}"
cp "${out}"/*_isoform_coverage.png "${out}"/*_isoform_coverage.tsv "${share}/"
echo "[isoform coverage] done: ${out}"
echo "[isoform coverage] files to share (no patient data):"
ls -l "${share}"
