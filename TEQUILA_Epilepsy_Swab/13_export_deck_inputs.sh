#!/bin/bash
# Pack the step-10 outputs needed to update a hand-edited slide deck into one small archive on scratch:
#   - splicing event figures and tables of the target genes (results/figures/deck/<GENE>_event*.png,
#     <GENE>_events_drawn.tsv, <GENE>_splicing_events.tsv)
#   - spliced / unspliced read counts of the extra genes (results_extra/figures/dna/dna_background.tsv)
#   - patient-variant figures already shown in the deck (variant_types, variant_coverage_<GENE>,
#     variant_coverage_summary) and variant_readout_summary.tsv (counts only)
# The patient variant table and variant_coverage.tsv are not included. The archive stays on scratch: do not commit it.
# Runs on the login node in seconds (no job). Run after 10_slides.sh (main and GENE_SET=extra).
# Output: ${PROJECT_DIR}/deck_inputs.tar.gz
# Usage: bash 13_export_deck_inputs.sh
set -euo pipefail

_D="${TEQ_ANALYSIS_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${_D}/config.sh"

main_fig="${PROJECT_DIR}/results/figures"
extra_fig="${PROJECT_DIR}/results_extra/figures"
out="${PROJECT_DIR}/deck_inputs.tar.gz"

files=()
for gene in "${TARGET_GENES[@]}"; do
  for f in "${main_fig}/deck/${gene}"_event*.png "${main_fig}/deck/${gene}_events_drawn.tsv" \
           "${main_fig}/deck/${gene}_splicing_events.tsv"; do
    if [[ -s "${f}" ]]; then files+=("${f#${PROJECT_DIR}/}"); fi
  done
done
if [[ -s "${extra_fig}/dna/dna_background.tsv" ]]; then files+=("${extra_fig#${PROJECT_DIR}/}/dna/dna_background.tsv"); fi
variant_files=("${main_fig}/variants/variant_types.png" "${main_fig}/variants/variant_coverage_summary.png"
               "${main_fig}/variants/variant_readout_summary.tsv")
for gene in "${TARGET_GENES[@]}"; do variant_files+=("${main_fig}/variants/variant_coverage_${gene}.png"); done
for f in "${variant_files[@]}"; do
  if [[ -s "${f}" ]]; then files+=("${f#${PROJECT_DIR}/}"); fi
done

if (( ${#files[@]} == 0 )); then
  echo "nothing to pack: run 10_slides.sh and GENE_SET=extra bash 10_slides.sh first" >&2
  exit 1
fi
for gene in "${TARGET_GENES[@]}"; do
  [[ -s "${main_fig}/deck/${gene}_events_drawn.tsv" ]] || echo "warning: no ${gene}_events_drawn.tsv (10_slides.sh not run?)" >&2
done
[[ -s "${extra_fig}/dna/dna_background.tsv" ]] || echo "warning: no extra-gene dna_background.tsv (GENE_SET=extra bash 10_slides.sh not run?)" >&2

tar -czf "${out}" -C "${PROJECT_DIR}" "${files[@]}"
echo "packed ${#files[@]} files -> ${out}"
tar -tzf "${out}"
