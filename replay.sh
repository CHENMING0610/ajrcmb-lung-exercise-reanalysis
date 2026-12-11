#!/bin/sh
set -eu

cd "$(dirname "$0")"
output_dir=${1:-rebuilt}
python_bin=${AJRCMB_PYTHON:-python3}

if command -v shasum >/dev/null 2>&1; then
    shasum -a 256 -c SHA256SUMS.txt
else
    sha256sum -c SHA256SUMS.txt
fi

mkdir -p "$output_dir"
Rscript --vanilla analysis/fit_public_counts.R inputs "$output_dir"
Rscript --vanilla analysis/verify_public_counts.R "$output_dir"
Rscript --vanilla analysis/maier_descriptive.R inputs/maier/maier_three_organ_counts.tsv.gz \
    inputs/maier/GSE344069_metadata_chronicRW_RNAseq.csv.gz "$output_dir"
Rscript --vanilla analysis/organ_coverage_audit.R inputs "$output_dir/shared_organ_coverage.tsv"
Rscript --vanilla analysis/run_submission_stats.R . "$output_dir/submission_stats"
"$python_bin" analysis/audit_reds_selection.py . "$output_dir/submission_stats"
Rscript --vanilla analysis/arm_contrasts.R "$output_dir/submission_stats" "$output_dir/revised_statistics"
Rscript --vanilla analysis/rat_sensitivities.R inputs "$output_dir" "$output_dir/revised_statistics"
Rscript --vanilla analysis/reds_phase_contrasts.R "$output_dir" "$output_dir/revised_statistics"
Rscript --vanilla analysis/replay_lipid_context.R . "$output_dir/lipid_context"
"$python_bin" analysis/render_revised_figures.py \
    --animal-values "$output_dir/animal_values.tsv" \
    --model-results "$output_dir/submission_stats/sex_and_phase_models.tsv" \
    --lipid-benchmark "$output_dir/lipid_context/benchmark_reference_switch_ranks.tsv" \
    --output-dir "$output_dir/figures"

printf '\nRebuilt Table 1: %s/revised_statistics/table_1.tsv\n' "$output_dir"
printf 'Rebuilt figures: %s/figures\n' "$output_dir"
