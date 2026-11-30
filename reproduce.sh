#!/bin/sh
set -eu

root=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
mode=${1:-primary}
case "$mode" in
    primary | with-cages) ;;
    *) printf 'Usage: sh reproduce.sh [primary|with-cages]\n' >&2; exit 2 ;;
esac
out="$root/replay"
python=${AJRCMB_PYTHON:-python3}
mkdir -p "$out/rat" "$out/gene" "$out/mouse" "$out/figures"
MPLCONFIGDIR=${MPLCONFIGDIR:-"$out/.matplotlib"}
export MPLCONFIGDIR
cd "$root"
"$python" -c 'import matplotlib' || {
    printf 'Install the Python requirements before reproducing the figure.\n' >&2
    exit 1
}
"$python" scripts/verify_manifest.py
Rscript scripts/refit_rna.R "$root" "$out/rat" "$mode"
Rscript scripts/refit_protein_and_programs.R "$root/data/frozen/workspace" "$out/rat"
Rscript scripts/check_archived_statistics.R "$root/data/frozen"
Rscript scripts/run_two_gene_followup.R "$root/data/frozen" "$out/gene"
cp "$root/data/inputs/mouse_mapping.tsv" "$out/mouse/mouse_mapping.tsv"
Rscript scripts/wheel_lung.R "$root/data/frozen" "$out/mouse"
Rscript scripts/check_mouse_contrasts.R "$out/mouse"
Rscript scripts/refit_figure_2.R "$root/data/frozen" "$out/mouse" \
    "$out/figures/Figure_2_source.tsv" "$root/data/derived/figure_2_source.tsv"
"$python" scripts/check_cross_layer_and_cells.py "$out"
"$python" scripts/make_figure.py "$out/gene/original_gene_effects.tsv" "$out/figures/Figure_1"
"$python" scripts/make_figure_2.py "$out/figures/Figure_2_source.tsv" "$out/figures/Figure_2"
printf 'PASS AJRCMB manuscript replay (%s)\n' "$mode"
