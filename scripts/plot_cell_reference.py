#!/usr/bin/env python3
"""Plot per-unit pseudobulk expression in non-training reference datasets."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

LINEAGES = ["Epithelial", "Endothelial", "Mesenchymal", "Myeloid", "Lymphoid"]
COLORS = ["#D55E00", "#0072B2", "#009E73", "#696969", "#725096"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("per_unit_tsv", type=Path)
    parser.add_argument("output_stem", type=Path)
    args = parser.parse_args()
    data = pd.read_csv(args.per_unit_tsv, sep="\t")
    data = data[data.resolution.eq("lineage") & data.eligible_ge20_in_all_units].copy()
    data["value"] = np.log2(data.cpm + 1)
    plt.rcParams.update({
        "font.family": ["Arial", "DejaVu Sans"],
        "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6, "svg.fonttype": "none",
    })
    figure, grid = plt.subplots(2, 2, figsize=(6.8, 4.5), sharex=True, sharey=True)
    species_options = [("rat", "Rat reference (4 control units)"), ("human", "Human reference (3 donors)")]
    for column, (species, subtitle) in enumerate(species_options):
        for row, (gene, panel) in enumerate(zip(["Cyp4b1", "Fads1"], ("AB", "CD"))):
            ax = grid[row, column]
            subset = data[data.species.eq(species) & data.gene.eq(gene)]
            for x, (lineage, color) in enumerate(zip(LINEAGES, COLORS)):
                values = subset.loc[subset.cell_label.eq(lineage)].sort_values("unit").value.to_numpy()
                assert len(values) == 4 - column
                offsets = np.linspace(-0.13, 0.13, values.size)
                ax.scatter(x + offsets, values, c=color, linewidths=0.5, edgecolors="white", s=26, zorder=3)
                ax.hlines(np.median(values), x - 0.24, x + 0.24, color="#202020", linewidth=0.8, zorder=2)
            ax.text(-0.11, 1.10, panel[column], transform=ax.transAxes, fontweight="bold",
                    fontsize=10, ha="left", va="top")
            header = gene if species == "rat" else gene.upper()
            ax.set_title(header, fontstyle="italic", fontsize=9, pad=4)
            if row == 0:
                ax.annotate(subtitle, xy=(0.5, 1.21), xycoords="axes fraction",
                            ha="center", va="bottom", fontsize=9, fontweight="bold")
            ax.spines[["top", "right"]].set_visible(False)
            ax.set_xlim(-0.45, 4.45)
            ax.set_ylim(-0.3, 9.3)
            ax.yaxis.set_major_locator(MaxNLocator(integer=True, steps=[1, 2, 4, 8], nbins=4))
            ax.tick_params(axis="both", labelsize=7, width=0.6, length=2)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#DEDEDE", linewidth=0.45)
            ax.set_xticks(range(5), labels=LINEAGES, rotation=27, ha="right")
        grid[1, column].tick_params(axis="x", labelbottom=True)
    figure.supylabel("Pseudobulk expression, log₂(CPM + 1)", fontsize=8.5, x=0.033, y=0.55)
    figure.subplots_adjust(left=0.11, right=0.987, top=0.855, bottom=0.14, wspace=0.20, hspace=0.35)
    figure.savefig(args.output_stem.with_suffix(".pdf"))
    figure.savefig(args.output_stem.with_suffix(".png"), dpi=320)


if __name__ == "__main__":
    main()
